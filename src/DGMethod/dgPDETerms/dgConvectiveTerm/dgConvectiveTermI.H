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

#include "dgCompressibleBoundaryManager.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class UType, class FType>
inline void Foam::dgConvectiveTerm<UType, FType>::checkTypes() const
{
    static_assert
    (
        (std::is_same<UType, scalar>::value && std::is_same<FType, vector>::value)
     ||
        (std::is_same<UType, vector>::value && std::is_same<FType, tensor>::value),
        "dgConvectiveTerm: invalid (UType, FType) combination. "
        "Allowed: (scalar, vector) or (vector, tensor)"
    );
}


// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

template<class UType, class FType>
Foam::dgConvectiveTerm<UType, FType>::dgConvectiveTerm
(
    const word& termName,
    dgFluxSolver::equationType eqnType,
    dgFluxSolver::fluxType fluxType,
    const dgBasisField& basis,
    const GaussField<UType>& U,
    GaussField<FType>& F,
    dgFluxSolverManager& fluxSolver
)
:
    termName_(termName),
    eqnType_(eqnType),
    fluxType_(fluxType),
    cellID_(basis.cellID()),
    basis_(basis),
    U_(U),
    F_(new GaussField<FType>(F)),
    fluxSolver_(fluxSolver),
    termFluxSolver_(fluxSolver_.solver(termName_+"Flux", fluxType_))
{
    checkTypes();

    // Initialize flux field
    F_.ref().faceField().initFlux();

    // Set equation type in flux solver
    termFluxSolver_.setEquationType(eqnType_);
}

template<class UType, class FType>
Foam::dgConvectiveTerm<UType, FType>::dgConvectiveTerm
(
    const word& termName,
    dgFluxSolver::equationType eqnType,
    dgFluxSolver::fluxType fluxType,
    const dgBasisField& basis,
    const GaussField<UType>& U,
    const tmp<GaussField<FType>>& tF,
    dgFluxSolverManager& fluxSolver
)
:
    termName_(termName),
    eqnType_(eqnType),
    fluxType_(fluxType),
    cellID_(basis.cellID()),
    basis_(basis),
    U_(U),
    F_(tF),
    fluxSolver_(fluxSolver),
    termFluxSolver_(fluxSolver_.solver(termName_+"Flux", fluxType_))
{
    checkTypes();

    // Initialize flux field
    F_.ref().faceField().initFlux();

    // Set equation type in flux solver
    termFluxSolver_.setEquationType(eqnType_);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class UType, class FType>
void Foam::dgConvectiveTerm<UType, FType>::updateFlux()
{
    faceGaussField<FType>& fluxFace = F_.ref().faceField();
    const objectRegistry& obr = fluxFace.dgMesh()->getFvMesh();

    const dgCompressibleBoundaryManager* compressibleBC = nullptr;

    if
    (
        obr.foundObject<dgCompressibleBoundaryManager>
        (
            "dgCompressibleBoundaryManager"
        )
    )
    {
        compressibleBC =
            &obr.lookupObject<dgCompressibleBoundaryManager>
            (
                "dgCompressibleBoundaryManager"
            );
    }

    bool hasSolverFace = false;

    for (label faceI = 0; faceI < fluxFace.nFaces(); ++faceI)
    {
        if (!fluxFace.isBoundary(faceI) || fluxFace.isProcessorPatch(faceI))
        {
            hasSolverFace = true;
            break;
        }

        // Keep the original all-Riemann behavior for non-compressible users.
        if (!compressibleBC)
        {
            hasSolverFace = true;
            break;
        }

        const label patchID = fluxFace.getOwnerPatchID(faceI);

        if
        (
            compressibleBC->boundaryField(patchID).fluxApproach()
         == dgCompressibleBoundaryField::riemann
        )
        {
            hasSolverFace = true;
            break;
        }
    }

    if (hasSolverFace)
    {
        termFluxSolver_.computeFlux
        (
            cellID_,
            fluxFace,
            U_.faceField()
        );
    }

    if (!compressibleBC)
    {
        return;
    }

    for (label faceI = 0; faceI < fluxFace.nFaces(); ++faceI)
    {
        if (!fluxFace.isBoundary(faceI) || fluxFace.isProcessorPatch(faceI))
        {
            continue;
        }

        const label patchID = fluxFace.getOwnerPatchID(faceI);

        if
        (
            compressibleBC->boundaryField(patchID).fluxApproach()
         != dgCompressibleBoundaryField::prescribed
        )
        {
            continue;
        }

        const vector& n = fluxFace.normals()[faceI];

        for (label gaussI = 0; gaussI < fluxFace.nGaussPerFace(); ++gaussI)
        {
            const FType& FBC = fluxFace.midValueOnFace(faceI, gaussI);

            if constexpr (std::is_same<FType, vector>::value)
            {
                fluxFace.fluxOnFace(faceI, gaussI) = (FBC & n)*n;
            }
            else
            {
                fluxFace.fluxOnFace(faceI, gaussI) = FBC & n;
            }
        }
    }
}


// ************************************************************************* //
