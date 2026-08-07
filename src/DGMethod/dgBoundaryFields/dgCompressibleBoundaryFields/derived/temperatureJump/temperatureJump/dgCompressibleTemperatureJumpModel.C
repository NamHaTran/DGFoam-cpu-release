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

#include "dgCompressibleTemperatureJumpModel.H"
#include "dgField.H"
#include "dgGeomMesh.H"
#include "dgThermoConservative.H"
#include "fvPatch.H"
#include "volFields.H"

namespace Foam
{

defineTypeNameAndDebug(dgCompressibleTemperatureJumpModel, 0);
defineRunTimeSelectionTable(dgCompressibleTemperatureJumpModel, dictionary);

dgCompressibleTemperatureJumpModel::dgCompressibleTemperatureJumpModel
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
    dict_(dict),
    TFieldPtr_(nullptr),
    TFieldName_(word::null)
{
    if (dict.found("TField"))
    {
        TFieldName_ = dict.get<word>("TField");

        if (!dgMesh_.getFvMesh().foundObject<volScalarField>(TFieldName_))
        {
            FatalIOErrorInFunction(dict)
                << "Requested TField '" << TFieldName_ << "' was not found "
                << "in the fvMesh objectRegistry"
                << exit(FatalIOError);
        }

        TFieldPtr_ =
            &dgMesh_.getFvMesh().lookupObjectRef<volScalarField>(TFieldName_);
    }
}


autoPtr<dgCompressibleTemperatureJumpModel>
dgCompressibleTemperatureJumpModel::New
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
            << "Unknown temperature jump model: " << modelName << nl
            << "Valid temperature jump models are: "
            << dictionaryConstructorTablePtr_->toc()
            << exit(FatalIOError);
    }

    autoPtr<dgCompressibleTemperatureJumpModel> model =
        cstrIter()(patch, dgMesh, thermo, dict);

    if
    (
        !derivedBoundaryTemperatureJumpIds::isConcreteTemperatureJumpModelId
        (
            model->modelId()
        )
    )
    {
        FatalIOErrorInFunction(dict)
            << "Temperature-jump model " << model->type()
            << " returned unregistered model ID " << model->modelId() << ". "
            << "ID 0 is reserved for the temperatureJump base class. "
            << "Add a unique positive ID to derivedBoundaryTemperatureJumpIds.H "
            << "and override modelId()."
            << exit(FatalIOError);
    }

    return model;
}


void dgCompressibleTemperatureJumpModel::writeBoundaryTemperature
(
    const dgCompressibleBoundaryState& state,
    const scalar T
) const
{
    if (!TFieldPtr_)
    {
        return;
    }

    const label globalFaceID =
        dgMesh_.cells()[state.cellID]->faces()[state.faceLocalID];
    const label patchFaceID =
        dgMesh_.getLocalFaceID(globalFaceID, patch_.index());

    // Boundary volFields only store one value per face.  Since the jump model
    // is evaluated once per Gauss point, the last Gauss point visited on a
    // face intentionally overwrites earlier writes for the same face.
    TFieldPtr_->boundaryFieldRef()[patch_.index()][patchFaceID] = T;
}

} // End namespace Foam

// ************************************************************************* //
