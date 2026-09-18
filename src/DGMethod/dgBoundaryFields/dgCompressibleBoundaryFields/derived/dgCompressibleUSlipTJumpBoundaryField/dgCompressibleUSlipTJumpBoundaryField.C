/*---------------------------------------------------------------------------*\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     |
    \\\\  /    A nd           | www.openfoam.com
     \\\/     M anipulation  |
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

#include "dgCompressibleUSlipTJumpBoundaryField.H"
#include "dgCompressibleTemperatureJumpModel.H"
#include "dgCompressibleVelocitySlipModel.H"
#include "dgThermoConservative.H"
#include "addToRunTimeSelectionTable.H"

#include <type_traits>

namespace Foam
{

defineTypeNameAndDebug(dgCompressibleUSlipTJumpBoundaryField, 0);
addToRunTimeSelectionTable
(
    dgCompressibleBoundaryField,
    dgCompressibleUSlipTJumpBoundaryField,
    dictionary
);

dgCompressibleUSlipTJumpBoundaryField::
dgCompressibleUSlipTJumpBoundaryField
(
    const fvPatch& patch,
    const dgGeomMesh& dgMesh,
    const dgThermoConservative& thermo,
    const dictionary& dict
)
:
    dgCompressibleBoundaryField(patch, dgMesh, thermo, dict),
    UField_(dict.lookupOrDefault<word>("UField", word("U"))),
    TField_(dict.lookupOrDefault<word>("TField", word("T"))),
    U_(dgMesh.getFvMesh().lookupObject<dgField<vector>>(UField_)),
    T_(dgMesh.getFvMesh().lookupObject<dgField<scalar>>(TField_)),
    TWall_(dict.get<scalar>("TValue")),
    UWall_(dict.lookupOrDefault<vector>("Uwall", vector::zero)),
    USlipModel_(nullptr),
    TJumpModel_(nullptr),
    gpuUSlipConfig_(),
    gpuTJumpConfig_()
{
    gpuUSlipConfig_.modelId =
        derivedBoundaryVelocitySlipIds::toLabel
        (
            derivedBoundaryVelocitySlipIds::velocitySlipModel::
                velocitySlipBase
        );
    gpuTJumpConfig_.modelId =
        derivedBoundaryTemperatureJumpIds::toLabel
        (
            derivedBoundaryTemperatureJumpIds::temperatureJumpModel::
                temperatureJumpBase
        );

    {
        const dictionary& coeffDict =
            dict.found("USlipCoefficients")
          ? dict.subDict("USlipCoefficients")
          : dictionary::null;

        USlipModel_ = dgCompressibleVelocitySlipModel::New
        (
            dict.get<word>("USlipModel"),
            patch,
            dgMesh,
            thermo,
            coeffDict
        );
        USlipModel_->writeGpuConfig(gpuUSlipConfig_);
    }

    {
        const dictionary& coeffDict =
            dict.found("TJumpCoefficients")
          ? dict.subDict("TJumpCoefficients")
          : dictionary::null;

        TJumpModel_ = dgCompressibleTemperatureJumpModel::New
        (
            dict.get<word>("TJumpModel"),
            patch,
            dgMesh,
            thermo,
            coeffDict
        );
        TJumpModel_->writeGpuConfig(gpuTJumpConfig_);
    }
}


#include "uSlipTJumpUpdateConservativeFieldStatesI.H"
#include "uSlipTJumpUpdatePrimitiveFieldStatesI.H"

void dgCompressibleUSlipTJumpBoundaryField::checkPatchType() const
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
