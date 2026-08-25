/*---------------------------------------------------------------------------*\\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     |
    \\\\  /    A nd           |
     \\\\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2024 OpenCFD Ltd.
    Copyright (C) 2024-2025 Ha Nam Tran
-------------------------------------------------------------------------------
License
    This file is part of DGFoam.
\*---------------------------------------------------------------------------*/

#include "dgCompressibleSymmetryBoundaryField.H"
#include "dgThermoConservative.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
defineTypeNameAndDebug(dgCompressibleSymmetryBoundaryField, 0);
addToRunTimeSelectionTable
(
    dgCompressibleBoundaryField,
    dgCompressibleSymmetryBoundaryField,
    dictionary
);

dgCompressibleSymmetryBoundaryField::dgCompressibleSymmetryBoundaryField
(
    const fvPatch& patch,
    const dgGeomMesh& dgMesh,
    const dgThermoConservative& thermo,
    const dictionary& dict
)
:
    dgCompressibleBoundaryField(patch, dgMesh, thermo, dict)
{}

#include "compressibleSymmetryUpdateConservativeFieldStatesI.H"
#include "compressibleSymmetryUpdateAdditionalFieldStatesI.H"
#include "compressibleSymmetryUpdatePrimitiveFieldStatesI.H"

void dgCompressibleSymmetryBoundaryField::checkPatchType() const
{
    if (this->patch_.type() != "symmetry")
    {
        FatalErrorInFunction
            << "Boundary condition " << this->type() << " can only "
            << "be applied to patch type:\n"
            << "    symmetry\n"
            << "but patch " << this->patch_.name()
            << " is of type " << this->patch_.type() << nl
            << exit(FatalError);
    }
}
} // End namespace Foam

// ************************************************************************* //
