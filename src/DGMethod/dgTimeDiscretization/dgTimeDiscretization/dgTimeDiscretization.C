/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2024 OpenCFD Ltd.
    Copyright (C) 2024-2026 Ha Nam Tran
-------------------------------------------------------------------------------
License
    This file is part of DGFoam.

    DGFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    DGFoam is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "dgTimeDiscretization.H"
#include "IOstreams.H"
#include "PstreamReduceOps.H"
#include "error.H"
#include <cmath>

namespace Foam
{

// * * * * * * * * * * * * * Constructors * * * * * * * * * * * * * * //

dgTimeDiscretization::dgTimeDiscretization
(
    const dictionary& dgSchemesDict,
    Time& runTime,
    const dgGeomMesh& mesh
)
:
    runTime_(runTime),
    mesh_(mesh),
    ddtSchemeDict_(dgSchemesDict.subDict("ddtSchemes")),
    schemeType_(word::null),
    timeScheme_(nullptr),
    nStage_(0),
    stageI_(0),
    timeStepStarted_(false),
    localTimeStepping_(false),
    localTimeStepMaxRatio_(20),
    localDeltaT_(mesh.nCells(), runTime.deltaTValue()),
    residualMonitor_(runTime, mesh.getFvMesh())
{
    if (!ddtSchemeDict_.found("scheme"))
    {
        FatalIOErrorInFunction(dgSchemesDict)
            << "Missing entry 'ddtSchemes/scheme'." << nl
            << exit(FatalIOError);
    }

    schemeType_ = ddtSchemeDict_.get<word>("scheme");
    localTimeStepping_ =
        ddtSchemeDict_.getOrDefault<Switch>("localTimeStepping", false);
    localTimeStepMaxRatio_ =
        ddtSchemeDict_.getOrDefault<scalar>("localTimeStepMaxRatio", 20);

    if (localTimeStepping_ && localTimeStepMaxRatio_ < 1)
    {
        FatalIOErrorInFunction(ddtSchemeDict_)
            << "Entry 'localTimeStepMaxRatio' must be >= 1 when "
            << "localTimeStepping is enabled, but got "
            << localTimeStepMaxRatio_ << '.'
            << exit(FatalIOError);
    }

    dictionary schemeDict(ddtSchemeDict_);

    // Optional coefficient block: ddtSchemeCoeffs/<SchemeName>Coeffs
    if (dgSchemesDict.found("ddtSchemeCoeffs"))
    {
        const dictionary& coeffsRoot = dgSchemesDict.subDict("ddtSchemeCoeffs");
        const word coeffKey(schemeType_ + "Coeffs");

        if (coeffsRoot.found(coeffKey))
        {
            schemeDict = coeffsRoot.subDict(coeffKey);
        }
    }

    timeScheme_.reset
    (
        dgTimeScheme::New("ddtScheme", schemeType_, schemeDict, mesh_).ptr()
    );

    // Cache stage count so the solver can drive the stage loop directly.
    nStage_ = timeScheme_().nStages();
    timeScheme_().setStage(stageI_);
}


// * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void dgTimeDiscretization::writeInfo(Ostream& os) const
{
    os  << "dgTimeDiscretization:" << nl
        << "  scheme : " << schemeType_ << nl
        << "  stages : " << nStage_ << nl;

    writeParameters(os);

    os << nl;
}


void dgTimeDiscretization::writeParameters(Ostream& os) const
{
    bool wroteHeader = false;

    if (localTimeStepping_)
    {
        if (!wroteHeader)
        {
            os << "  parameters:" << nl;
            wroteHeader = true;
        }

        os  << "    localTimeStepping : enabled" << nl
            << "    localTimeStepMaxRatio : "
            << localTimeStepMaxRatio_ << nl;
    }
}


void dgTimeDiscretization::setDeltaT(const scalar dt)
{
    if (dt <= SMALL)
    {
        FatalErrorInFunction
            << "Non-positive deltaT = " << dt
            << abort(FatalError);
    }

    runTime_.setDeltaT(dt);

    if (localTimeStepping_)
    {
        localDeltaT_.setSize(mesh_.nCells(), dt);
    }
}


void dgTimeDiscretization::setDeltaT(const List<scalar>& cellDeltaT)
{
    if (cellDeltaT.size() != mesh_.nCells())
    {
        FatalErrorInFunction
            << "cellDeltaT size " << cellDeltaT.size()
            << " does not match the local DG cell count "
            << mesh_.nCells() << '.'
            << abort(FatalError);
    }

    scalar dtMin = GREAT;

    forAll(cellDeltaT, cellI)
    {
        const scalar dtCell = cellDeltaT[cellI];

        if (dtCell <= SMALL)
        {
            FatalErrorInFunction
                << "Non-positive candidate cellDeltaT for cell " << cellI
                << ": " << dtCell
                << abort(FatalError);
        }

        dtMin = min(dtMin, dtCell);
    }

    reduce(dtMin, minOp<scalar>());

    if (dtMin <= SMALL || dtMin == GREAT)
    {
        FatalErrorInFunction
            << "Computed non-positive global deltaT = " << dtMin
            << abort(FatalError);
    }

    if (!localTimeStepping_)
    {
        runTime_.setDeltaT(dtMin);
        return;
    }

    localDeltaT_.setSize(cellDeltaT.size());

    const scalar maxLocalDeltaT =
        localTimeStepMaxRatio_ < GREAT
      ? localTimeStepMaxRatio_*dtMin
      : GREAT;

    scalar localDtMin = GREAT;
    scalar localDtMax = Zero;
    scalar localDtSum = Zero;
    label nLocalDt = localDeltaT_.size();

    forAll(cellDeltaT, cellI)
    {
        localDeltaT_[cellI] = min(cellDeltaT[cellI], maxLocalDeltaT);
        localDtMin = min(localDtMin, localDeltaT_[cellI]);
        localDtMax = max(localDtMax, localDeltaT_[cellI]);
        localDtSum += localDeltaT_[cellI];
    }

    reduce(localDtMin, minOp<scalar>());
    reduce(localDtMax, maxOp<scalar>());
    reduce(localDtSum, sumOp<scalar>());
    reduce(nLocalDt, sumOp<label>());

    if (localDtMin <= SMALL || localDtMin == GREAT)
    {
        FatalErrorInFunction
            << "Computed non-positive localDeltaT minimum = " << localDtMin
            << abort(FatalError);
    }

    runTime_.setDeltaT(localDtMin);

    Info<< "localDeltaT min/mean/max = "
        << localDtMin << " / "
        << localDtSum/max(scalar(nLocalDt), scalar(1)) << " / "
        << localDtMax << nl;
}


void dgTimeDiscretization::updateResiduals()
{
    if (stageI_ != 0) return;

    const wordList& scalars = timeScheme_().scalarFieldNames();
    const wordList& vectors = timeScheme_().vectorFieldNames();
    wordList names(scalars.size() + 3*vectors.size());
    wordList fields(names.size());
    List<scalar> sums(names.size(), Zero);
    scalar volume = 0;
    label invalid = 0;
    forAll(mesh_.cells(), cellI)
    {
        const scalar cellVolume = mesh_.cells()[cellI]->volume();
        if (!std::isfinite(cellVolume) || cellVolume <= 0) invalid = 1;
        volume += cellVolume;
        const List<scalar>& mass = mesh_.cells()[cellI]->massMatrixDiag();
        forAll(mass, dofI)
        {
            if (!std::isfinite(mass[dofI]) || mass[dofI] <= 0)
            {
                invalid = 1;
                continue;
            }
            label component = 0;
            forAll(scalars, fieldI)
            {
                const scalar r = timeScheme_().scalarResidual
                    (scalars[fieldI], 0)[cellI][dofI];
                const scalar value = sqr(r)/mass[dofI];
                if (!std::isfinite(value)) invalid = 1;
                else sums[component] += value;
                ++component;
            }
            forAll(vectors, fieldI)
            {
                const vector& r = timeScheme_().vectorResidual
                    (vectors[fieldI], 0)[cellI][dofI];
                for (direction cmpt = 0; cmpt < 3; ++cmpt)
                {
                    const scalar value = sqr(r[cmpt])/mass[dofI];
                    if (!std::isfinite(value)) invalid = 1;
                    else sums[component] += value;
                    ++component;
                }
            }
        }
    }
    reduce(invalid, maxOp<label>());
    reduce(volume, sumOp<scalar>());
    if (invalid || !std::isfinite(volume) || volume <= 0)
    {
        FatalErrorInFunction << "Invalid residual, mass diagonal or cell volume"
            << exit(FatalError);
    }
    label component = 0;
    forAll(scalars, i)
    {
        names[component] = fields[component] = scalars[i];
        ++component;
    }
    const char* suffix[] = {"x", "y", "z"};
    forAll(vectors, i)
    {
        for (direction cmpt = 0; cmpt < 3; ++cmpt)
        {
            names[component] = vectors[i] + suffix[cmpt];
            fields[component++] = vectors[i];
        }
    }
    forAll(sums, i)
    {
        reduce(sums[i], sumOp<scalar>());
        sums[i] = sqrt(sums[i]/volume);
    }
    residualMonitor_.update(names, fields, sums);
}


void dgTimeDiscretization::writeResiduals(Ostream& os) const
{
    if (stageI_ == 0) residualMonitor_.write(os);
}

} // End namespace Foam

// ************************************************************************* //
