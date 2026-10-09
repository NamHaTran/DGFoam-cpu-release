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

#include "TVBLimiter.H"
#include "IOstreams.H"
#include "PstreamReduceOps.H"
#include "error.H"

namespace Foam
{

defineTypeNameAndDebug(TVBLimiter, 0);
DGF_REGISTER_MODEL
(
    dgLimiter,
    TVBLimiter,
    dictionary
);

namespace
{

template<class Type>
label oppositeFaceIndex
(
    const faceGaussField<Type>& faceField,
    const label cellID,
    const label localFaceI
)
{
    const dgGeomFace& face = *faceField.faces()[localFaceI];
    const vector normal =
        face.ownerId() == cellID ? face.normal() : -face.normal();
    label opposite = -1;
    // A one-dimensional stencil needs two nearly parallel, opposing faces.
    scalar smallestDot = -0.99;

    forAll(faceField.faces(), candidateI)
    {
        if (candidateI == localFaceI)
        {
            continue;
        }

        const dgGeomFace& candidate = *faceField.faces()[candidateI];
        const vector candidateNormal =
            candidate.ownerId() == cellID
          ? candidate.normal() : -candidate.normal();
        const scalar dot = normal & candidateNormal;

        if (dot < smallestDot)
        {
            smallestDot = dot;
            opposite = candidateI;
        }
    }

    return opposite;
}


template<class Type>
scalar directionalCellSize
(
    const faceGaussField<Type>& faceField,
    const label localFaceI,
    const label oppositeFaceI
)
{
    const dgGeomFace& face = *faceField.faces()[localFaceI];
    const dgGeomFace& opposite = *faceField.faces()[oppositeFaceI];
    return max
    (
        mag((face.centre() - opposite.centre()) & face.normal()),
        VSMALL
    );
}

scalar scalarMinmod(const List<scalar>& args)
{
    if (args.empty())
    {
        return Zero;
    }

    const scalar sign0 = sign(args[0]);
    scalar minAbs = mag(args[0]);

    forAll(args, i)
    {
        if (sign(args[i]) != sign0)
        {
            return Zero;
        }

        minAbs = min(minAbs, mag(args[i]));
    }

    return sign0*minAbs;
}


scalar tvbMinmodValue(const List<scalar>& args, const scalar condition)
{
    if (args.empty())
    {
        return Zero;
    }

    if (mag(args[0]) <= condition)
    {
        return args[0];
    }

    return scalarMinmod(args);
}


scalar vectorComponentValue(const vector& v, const direction cmpt)
{
    switch (cmpt)
    {
        case vector::X:
            return v.x();

        case vector::Y:
            return v.y();

        default:
            return v.z();
    }
}


scalar cellMean(const dgField<scalar>& field, const label cellID)
{
    const List<scalar>& modes = field.dof()[cellID].dof();

    if (modes.empty())
    {
        FatalErrorInFunction
            << "Scalar DG field '" << field.name() << "' has no DoF in cell "
            << cellID << '.'
            << abort(FatalError);
    }

    return modes[0];
}


scalar cellMean
(
    const dgField<vector>& field,
    const label cellID,
    const direction cmpt
)
{
    const List<vector>& modes = field.dof()[cellID].dof();

    if (modes.empty())
    {
        FatalErrorInFunction
            << "Vector DG field '" << field.name() << "' has no DoF in cell "
            << cellID << '.'
            << abort(FatalError);
    }

    return vectorComponentValue(modes[0], cmpt);
}


inline bool isSymmetryPatchType(const word& type)
{
    return type == "symmetry" || type == "symmetryPlane";
}


template<class Type>
bool usePhysicalSymmetryState
(
    const faceGaussField<Type>& faceField,
    const label localFaceI
)
{
    if (!faceField.isBoundary(localFaceI))
    {
        return false;
    }

    const label patchID = faceField.getOwnerPatchID(localFaceI);

    if (patchID < 0)
    {
        return false;
    }

    const word& patchType =
        faceField.dgMesh()->getFvMesh().boundary()[patchID].type();

    return isSymmetryPatchType(patchType);
}


scalar weightedFaceMean
(
    const faceGaussField<scalar>& faceField,
    const label localFaceI,
    const bool usePlus
)
{
    const dgGeomFace& face = *faceField.faces()[localFaceI];
    const List<scalar>& weights = face.weights();
    const List<scalar>& J2D = face.J2D();

    scalar sumVal = Zero;
    scalar sumArea = Zero;

    forAll(weights, gpI)
    {
        const scalar ds = weights[gpI]*J2D[gpI];
        const scalar value =
            usePlus && usePhysicalSymmetryState(faceField, localFaceI)
          ? faceField.midValueOnFace(localFaceI, gpI)
          : usePlus
          ? faceField.plusValueOnFace(localFaceI, gpI)
          : faceField.minusValueOnFace(localFaceI, gpI);

        sumVal += ds*value;
        sumArea += ds;
    }

    return sumVal/max(sumArea, VSMALL);
}


scalar weightedFaceMean
(
    const faceGaussField<vector>& faceField,
    const label localFaceI,
    const direction cmpt,
    const bool usePlus
)
{
    const dgGeomFace& face = *faceField.faces()[localFaceI];
    const List<scalar>& weights = face.weights();
    const List<scalar>& J2D = face.J2D();

    scalar sumVal = Zero;
    scalar sumArea = Zero;

    forAll(weights, gpI)
    {
        const scalar ds = weights[gpI]*J2D[gpI];
        const vector value =
            usePlus && usePhysicalSymmetryState(faceField, localFaceI)
          ? faceField.midValueOnFace(localFaceI, gpI)
          : usePlus
          ? faceField.plusValueOnFace(localFaceI, gpI)
          : faceField.minusValueOnFace(localFaceI, gpI);

        sumVal += ds*vectorComponentValue(value, cmpt);
        sumArea += ds;
    }

    return sumVal/max(sumArea, VSMALL);
}


scalar thetaFromJumps
(
    const scalar originalJump,
    const scalar limitedJump,
    const scalar tolerance
)
{
    if (mag(limitedJump - originalJump) <= tolerance)
    {
        return scalar(1);
    }

    if (mag(originalJump) <= tolerance)
    {
        return scalar(0);
    }

    const scalar ratio = limitedJump/originalJump;

    return min(max(ratio, scalar(0)), scalar(1));
}


void scaleHighOrderModes
(
    cellDof<scalar>& modes,
    const scalar theta
)
{
    for (label modeI = 1; modeI < modes.nDof(); ++modeI)
    {
        modes[modeI] *= theta;
    }
}


void scaleHighOrderModes
(
    cellDof<vector>& modes,
    const scalar theta
)
{
    for (label modeI = 1; modeI < modes.nDof(); ++modeI)
    {
        modes[modeI] *= theta;
    }
}

} // End anonymous namespace


void TVBLimiter::validateCoeffs(const dictionary& dict) const
{
    if (M_ < 0)
    {
        FatalIOErrorInFunction(dict)
            << "Entry 'M' must be non-negative, but got "
            << M_ << '.'
            << exit(FatalIOError);
    }

    if (tolerance_ <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "Entry 'tolerance' must be positive, but got "
            << tolerance_ << '.'
            << exit(FatalIOError);
    }
}


bool TVBLimiter::limitScalarField
(
    dgField<scalar>& field,
    const label cellID
) const
{
    if (!field.hasDof() || field.dof()[cellID].nDof() <= 1)
    {
        return false;
    }

    const dgGeomCell& cell = *mesh_.cells()[cellID];
    const scalar meanP = cellMean(field, cellID);
    const labelList& neighbours = cell.neighborCells();
    const faceGaussField<scalar>& faceField =
        field.gaussFields()[cellID].faceField();

    scalar theta = scalar(1);
    List<scalar> args(3, Zero);

    forAll(neighbours, localFaceI)
    {
        const label neighID = neighbours[localFaceI];

        if (neighID < 0 && !includeBoundaryFaces_)
        {
            continue;
        }

        const label oppositeFaceI =
            oppositeFaceIndex(faceField, cellID, localFaceI);
        const bool hasOpposite =
            oppositeFaceI >= 0
         && (neighbours[oppositeFaceI] >= 0 || includeBoundaryFaces_);
        args.setSize(hasOpposite ? 3 : 2);
        const scalar h = hasOpposite
          ? directionalCellSize(faceField, localFaceI, oppositeFaceI)
          : max(cell.cellSize(), VSMALL);
        const scalar condition = M_*sqr(h);

        args[0] = weightedFaceMean(faceField, localFaceI, false) - meanP;

        if (neighID >= 0)
        {
            args[1] = cellMean(field, neighID) - meanP;
        }
        else
        {
            args[1] = weightedFaceMean(faceField, localFaceI, true) - meanP;
        }

        if (hasOpposite)
        {
            const label oppositeNeighID = neighbours[oppositeFaceI];
            args[2] = meanP -
            (
                oppositeNeighID >= 0
              ? cellMean(field, oppositeNeighID)
              : weightedFaceMean(faceField, oppositeFaceI, true)
            );
        }

        theta =
            min
            (
                theta,
                thetaFromJumps
                (
                    args[0],
                    tvbMinmodValue(args, condition),
                    tolerance_
                )
            );
    }

    if (theta >= scalar(1) - tolerance_)
    {
        return false;
    }

    scaleHighOrderModes(field.dof()[cellID], theta);

    return true;
}


bool TVBLimiter::limitVectorField
(
    dgField<vector>& field,
    const label cellID
) const
{
    if (!field.hasDof() || field.dof()[cellID].nDof() <= 1)
    {
        return false;
    }

    const dgGeomCell& cell = *mesh_.cells()[cellID];
    const labelList& neighbours = cell.neighborCells();
    const faceGaussField<vector>& faceField =
        field.gaussFields()[cellID].faceField();

    scalar theta = scalar(1);
    List<scalar> args(3, Zero);

    for (direction cmpt = 0; cmpt < vector::nComponents; ++cmpt)
    {
        const scalar meanP = cellMean(field, cellID, cmpt);

        forAll(neighbours, localFaceI)
        {
            const label neighID = neighbours[localFaceI];

            if (neighID < 0 && !includeBoundaryFaces_)
            {
                continue;
            }

            const label oppositeFaceI =
                oppositeFaceIndex(faceField, cellID, localFaceI);
            const bool hasOpposite =
                oppositeFaceI >= 0
             && (neighbours[oppositeFaceI] >= 0 || includeBoundaryFaces_);
            args.setSize(hasOpposite ? 3 : 2);
            const scalar h = hasOpposite
              ? directionalCellSize(faceField, localFaceI, oppositeFaceI)
              : max(cell.cellSize(), VSMALL);
            const scalar condition = M_*sqr(h);

            args[0] =
                weightedFaceMean(faceField, localFaceI, cmpt, false) - meanP;

            if (neighID >= 0)
            {
                args[1] = cellMean(field, neighID, cmpt) - meanP;
            }
            else
            {
                args[1] =
                    weightedFaceMean(faceField, localFaceI, cmpt, true) - meanP;
            }

            if (hasOpposite)
            {
                const label oppositeNeighID = neighbours[oppositeFaceI];
                args[2] = meanP -
                (
                    oppositeNeighID >= 0
                  ? cellMean(field, oppositeNeighID, cmpt)
                  : weightedFaceMean
                    (
                        faceField, oppositeFaceI, cmpt, true
                    )
                );
            }

            theta =
                min
                (
                    theta,
                    thetaFromJumps
                    (
                        args[0],
                        tvbMinmodValue(args, condition),
                        tolerance_
                    )
                );
        }
    }

    if (theta >= scalar(1) - tolerance_)
    {
        return false;
    }

    scaleHighOrderModes(field.dof()[cellID], theta);

    return true;
}


void TVBLimiter::preCorrect()
{
    dgLimiter::preCorrect();
    currentCellLimited_ = false;
}


void TVBLimiter::limitField
(
    dgField<scalar>& field,
    const label cellID
)
{
    currentCellLimited_ =
        limitScalarField(field, cellID) || currentCellLimited_;
}


void TVBLimiter::limitField
(
    dgField<vector>& field,
    const label cellID
)
{
    currentCellLimited_ =
        limitVectorField(field, cellID) || currentCellLimited_;
}


TVBLimiter::TVBLimiter
(
    const dictionary& dict,
    const dgGeomMesh& mesh
)
:
    dgLimiter(dict, mesh),
    M_(dict.lookupOrDefault<scalar>("M", 50.0)),
    includeBoundaryFaces_(dict.lookupOrDefault<bool>("includeBoundaryFaces", true)),
    tolerance_(dict.lookupOrDefault<scalar>("tolerance", 1.0e-10)),
    currentCellLimited_(false)
{
    validateCoeffs(dict);
}


void TVBLimiter::read(const dictionary& dict)
{
    dgLimiter::read(dict);

    M_ = dict.lookupOrDefault<scalar>("M", 50.0);
    includeBoundaryFaces_ =
        dict.lookupOrDefault<bool>("includeBoundaryFaces", true);
    tolerance_ = dict.lookupOrDefault<scalar>("tolerance", 1.0e-10);
    currentCellLimited_ = false;

    validateCoeffs(dict);
}


void TVBLimiter::correct()
{
    if (mesh_.pOrder() <= 0)
    {
        return;
    }

    if (hasDetector())
    {
        preCorrect();

        nLimitedCells_ = 0;
        detector_->resetDetectionState();

        for (label cellID = 0; cellID < mesh_.nCells(); ++cellID)
        {
            if (!detector_->detect(cellID))
            {
                continue;
            }

            ++nLimitedCells_;
            cacheLimitedCell(cellID);

            currentCellLimited_ = false;

            forAll(limitedFields_, fieldI)
            {
                limitCell(limitedFields_[fieldI], cellID);
            }
        }

        postCorrect();

        label nTroubledCells = detector_->nTroubledCells();
        reduce(nTroubledCells, sumOp<label>());

        Info<< "Limiter " << type()
            << " applied on " << nTroubledCells
            << " cell(s)." << nl;

        return;
    }

    preCorrect();

    nLimitedCells_ = 0;

    for (label cellID = 0; cellID < mesh_.nCells(); ++cellID)
    {
        currentCellLimited_ = false;

        forAll(limitedFields_, fieldI)
        {
            limitCell(limitedFields_[fieldI], cellID);
        }

        if (!currentCellLimited_)
        {
            continue;
        }

        ++nLimitedCells_;
        cacheLimitedCell(cellID);
    }

    postCorrect();

    label nLimitedCells = nLimitedCells_;
    reduce(nLimitedCells, sumOp<label>());

    Info<< "Limiter " << type()
        << " applied on " << nLimitedCells
        << " cell(s)." << nl;
}

} // End namespace Foam

// ************************************************************************* //
