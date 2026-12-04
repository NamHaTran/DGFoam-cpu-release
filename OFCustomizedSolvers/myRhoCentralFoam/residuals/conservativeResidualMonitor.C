/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2024 OpenCFD Ltd.
    Copyright (C) 2024-2025 Ha Nam Tran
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

#include "conservativeResidualMonitor.H"
#include "OSspecific.H"
#include "PstreamReduceOps.H"
#include <cmath>

namespace Foam
{
namespace
{

// Fixed ordering also validates compatibility of restart normalization data.
const wordList componentNames
({"rho", "rhoUx", "rhoUy", "rhoUz", "rhoE"});

} // End anonymous namespace


conservativeResidualMonitor::conservativeResidualMonitor
(
    Time& runTime,
    const fvMesh& mesh
)
:
    runTime_(runTime),
    state_
    (
        IOobject
        (
            "myRhoCentralFoamResidualState",
            runTime.timeName(),
            "uniform",
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        )
    ),
    reference_(Zero),
    samples_(0),
    history_()
{
    if (state_.found("components"))
    {
        const wordList savedNames(state_.get<wordList>("components"));
        if (savedNames != componentNames)
        {
            FatalErrorInFunction
                << "Incompatible residual components in " << state_.objectPath()
                << exit(FatalError);
        }
        reference_ = state_.get<FixedList<scalar, 5>>("references");
        samples_ = state_.get<label>("samples");
        if (samples_ < 0)
        {
            FatalErrorInFunction << "Invalid residual sample count"
                << exit(FatalError);
        }
        forAll(reference_, cmpt)
        {
            if (!std::isfinite(reference_[cmpt]) || reference_[cmpt] < 0)
            {
                FatalErrorInFunction << "Invalid residual normalization reference"
                    << exit(FatalError);
            }
        }
        Info<< "Restored conservative residual references after " << samples_
            << " samples" << endl;
    }
}


void conservativeResidualMonitor::sample
(
    const volScalarField& massRhs,
    const volVectorField& momentumRhs,
    const volScalarField& energyRhs
)
{
    const scalarField& volumes = massRhs.mesh().V();
    const scalarField& massValues = massRhs.primitiveField();
    const vectorField& momentumValues = momentumRhs.primitiveField();
    const scalarField& energyValues = energyRhs.primitiveField();
    FixedList<scalar, 5> sums(Zero);
    scalar volume = 0;
    bool invalid = false;

    forAll(volumes, celli)
    {
        const scalar cellVolume = volumes[celli];
        if (!std::isfinite(cellVolume) || cellVolume <= 0)
        {
            invalid = true;
            continue;
        }
        const FixedList<scalar, 5> rhs
        ({
            massValues[celli],
            momentumValues[celli].x(),
            momentumValues[celli].y(),
            momentumValues[celli].z(),
            energyValues[celli]
        });
        volume += cellVolume;
        forAll(sums, cmpt)
        {
            if (!std::isfinite(rhs[cmpt]))
            {
                invalid = true;
            }
            else
            {
                sums[cmpt] += cellVolume*sqr(rhs[cmpt]);
            }
        }
    }

    // Every rank participates, including ranks owning no cells.
    reduce(invalid, orOp<bool>());
    reduce(volume, sumOp<scalar>());
    forAll(sums, cmpt)
    {
        reduce(sums[cmpt], sumOp<scalar>());
    }
    if (invalid || !std::isfinite(volume) || volume <= 0)
    {
        FatalErrorInFunction << "Invalid spatial residual or cell volume"
            << exit(FatalError);
    }

    FixedList<scalar, 5> raw(Zero);
    FixedList<scalar, 5> normalized(Zero);
    const bool warmup = samples_ < 5;
    forAll(raw, cmpt)
    {
        if (!std::isfinite(sums[cmpt]) || sums[cmpt] < 0)
        {
            FatalErrorInFunction << "Invalid globally reduced residual for "
                << componentNames[cmpt] << exit(FatalError);
        }
        raw[cmpt] = std::sqrt(sums[cmpt]/volume);
        if (warmup || reference_[cmpt] == 0)
        {
            reference_[cmpt] = max(reference_[cmpt], raw[cmpt]);
        }
        normalized[cmpt] = reference_[cmpt] > 0
            ? raw[cmpt]/reference_[cmpt] : scalar(0);
        if (!std::isfinite(normalized[cmpt]))
        {
            FatalErrorInFunction << "Invalid normalized residual for "
                << componentNames[cmpt] << exit(FatalError);
        }
    }

    ++samples_;
    state_.set("components", componentNames);
    state_.set("references", reference_);
    state_.set("samples", samples_);

    if (Pstream::master())
    {
        if (!history_.valid())
        {
            const fileName directory
            (
                runTime_.globalPath()/"postProcessing"
               /"myRhoCentralFoamResiduals"/runTime_.timeName()
            );
            mkDir(directory);
            history_.reset(new OFstream(directory/"residuals.dat"));
            history_().precision(16);
            history_() << "# Spatial RHS sampled before the conservative update\n"
                << "# raw = sqrt(sum(V*rhs^2)/sum(V)); "
                << "normalized = raw/reference\n"
                << "# References: maximum of first five samples, then frozen; "
                << "zero reference initialized at first nonzero sample\n"
                << "# iteration simulationTime deltaT totalCpuTime_s wallTime_s";
            forAll(componentNames, cmpt)
            {
                history_() << ' ' << componentNames[cmpt] << "_raw";
            }
            forAll(componentNames, cmpt)
            {
                history_() << ' ' << componentNames[cmpt] << "_normalized";
            }
            forAll(componentNames, cmpt)
            {
                history_() << ' ' << componentNames[cmpt] << "_reference";
            }
            history_() << " warmup" << endl;
        }
        history_() << samples_ << ' ' << runTime_.value()
            << ' ' << runTime_.deltaTValue()
            << ' ' << runTime_.elapsedCpuTime()
            << ' ' << runTime_.elapsedClockTime();
        forAll(raw, cmpt)
        {
            history_() << ' ' << raw[cmpt];
        }
        forAll(normalized, cmpt)
        {
            history_() << ' ' << normalized[cmpt];
        }
        forAll(reference_, cmpt)
        {
            history_() << ' ' << reference_[cmpt];
        }
        history_() << ' ' << warmup << endl;
    }

    Info<< "Conservative spatial residuals: iteration " << samples_;
    if (warmup)
    {
        Info<< " (reference warmup " << samples_ << "/5)";
    }
    Info<< nl;
    forAll(raw, cmpt)
    {
        Info<< "    " << componentNames[cmpt]
            << ": raw = " << raw[cmpt]
            << ", normalized = " << normalized[cmpt] << nl;
    }
    Info<< endl;
}

} // End namespace Foam

// ************************************************************************* //
