/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | www.openfoam.com
    \\  /    A nd           |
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

#include "dgCompressibleVelocitySlipModel.H"
#include "dgField.H"
#include "dgGeomMesh.H"
#include "dgThermoConservative.H"
#include "fvPatch.H"

namespace Foam
{

defineTypeNameAndDebug(dgCompressibleVelocitySlipModel, 0);
defineRunTimeSelectionTable(dgCompressibleVelocitySlipModel, dictionary);

dgCompressibleVelocitySlipModel::dgCompressibleVelocitySlipModel
(
    const fvPatch& patch,
    const dgGeomMesh& dgMesh,
    const dgThermoConservative& thermo,
    const dictionary& dict
)
:
    patch_(patch),
    dgMesh_(dgMesh),
    thermo_(thermo),
    rho_(dgMesh_.getFvMesh().lookupObject<dgField<scalar>>("rho")),
    rhoU_(dgMesh_.getFvMesh().lookupObject<dgField<vector>>("rhoU")),
    dict_(dict)
{}


autoPtr<dgCompressibleVelocitySlipModel>
dgCompressibleVelocitySlipModel::New
(
    const word& modelName,
    const fvPatch& patch,
    const dgGeomMesh& dgMesh,
    const dgThermoConservative& thermo,
    const dictionary& dict
)
{
    auto cstrIter = dictionaryConstructorTablePtr_->find(modelName);

    if (!cstrIter.found())
    {
        FatalIOErrorInFunction(dict)
            << "Unknown velocity slip model: " << modelName << nl
            << "Valid velocity slip models are: "
            << dictionaryConstructorTablePtr_->toc()
            << exit(FatalIOError);
    }

    autoPtr<dgCompressibleVelocitySlipModel> model =
        cstrIter()(patch, dgMesh, thermo, dict);

    if
    (
        !derivedBoundaryModelIds::isConcreteModelGroupId
        (
            model->modelGroupId()
        )
     || model->modelGroupId()
        != derivedBoundaryModelIds::toLabel
        (
            derivedBoundaryModelIds::modelGroup::velocitySlip
        )
    )
    {
        FatalIOErrorInFunction(dict)
            << "Velocity-slip model " << model->type()
            << " returned incorrect model-group ID "
            << model->modelGroupId() << exit(FatalIOError);
    }

    if
    (
        !derivedBoundaryVelocitySlipIds::isConcreteVelocitySlipModelId
        (
            model->modelId()
        )
    )
    {
        FatalIOErrorInFunction(dict)
            << "Velocity-slip model " << model->type()
            << " returned unregistered model ID " << model->modelId() << ". "
            << "ID 0 is reserved for the velocitySlip base class. "
            << "Add a unique positive ID to derivedBoundaryVelocitySlipIds.H "
            << "and override modelId()."
            << exit(FatalIOError);
    }

    return model;
}
} // End namespace Foam

// ************************************************************************* //
