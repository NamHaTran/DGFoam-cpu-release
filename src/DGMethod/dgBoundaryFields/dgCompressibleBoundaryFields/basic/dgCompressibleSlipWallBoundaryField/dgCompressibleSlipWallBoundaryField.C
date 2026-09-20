/*---------------------------------------------------------------------------*\\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     |
    \\\\  /    A nd           |
     \\\\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2024 OpenCFD Ltd.
    Copyright (C) 2024-2026 Ha Nam Tran
-------------------------------------------------------------------------------
License
    This file is part of DGFoam.
\*---------------------------------------------------------------------------*/

#include "dgCompressibleSlipWallBoundaryField.H"
#include "dgThermoConservative.H"

namespace Foam
{
defineTypeNameAndDebug(dgCompressibleSlipWallBoundaryField, 0);
DGF_ADD_TO_RUNTIME_SELECTION_AND_MODEL_ID_TABLE
(
    dgCompressibleBoundaryField,
    dgCompressibleSlipWallBoundaryField,
    dictionary,
    dgCompressibleBoundaryFamily
);

dgCompressibleSlipWallBoundaryField::dgCompressibleSlipWallBoundaryField
(
    const fvPatch& patch,
    const dgGeomMesh& dgMesh,
    const dgThermoConservative& thermo,
    const dictionary& dict
)
:
    dgCompressibleSymmetryBoundaryField(patch, dgMesh, thermo, dict)
{}

void dgCompressibleSlipWallBoundaryField::checkPatchType() const
{
    if (this->patch_.type() != "wall")
    {
        FatalErrorInFunction
            << "Boundary condition " << this->type() << " can only "
            << "be applied to patch type:\n"
            << "    wall\n"
            << "but patch " << this->patch_.name()
            << " is of type " << this->patch_.type() << nl
            << exit(FatalError);
    }
}
} // End namespace Foam

// ************************************************************************* //
