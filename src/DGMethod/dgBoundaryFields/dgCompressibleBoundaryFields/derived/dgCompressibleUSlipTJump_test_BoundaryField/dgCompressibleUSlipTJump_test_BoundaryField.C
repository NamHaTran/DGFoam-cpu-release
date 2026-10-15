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

#include "dgCompressibleBoundaryThermo.H"
#include "dgCompressibleUSlipTJump_test_BoundaryField.H"
#include "dgCompressibleTemperatureJumpModel.H"
#include "dgCompressibleVelocitySlipModel.H"
#include "dgThermoConservative.H"

#include <cmath>
#include <type_traits>

namespace Foam
{

defineTypeNameAndDebug(dgCompressibleUSlipTJump_test_BoundaryField, 0);
DGF_REGISTER_MODEL
(
    dgCompressibleBoundaryField,
    dgCompressibleUSlipTJump_test_BoundaryField,
    dictionary
);

dgCompressibleUSlipTJump_test_BoundaryField::
dgCompressibleUSlipTJump_test_BoundaryField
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
    gpuUSlipConfig_.modelFamilyId =
        idRegistry::familyTraits<dgCompressibleVelocitySlipFamily>::familyId;
    gpuTJumpConfig_.modelFamilyId =
        idRegistry::familyTraits
        <
            dgCompressibleTemperatureJumpFamily
        >::familyId;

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


void dgCompressibleUSlipTJump_test_BoundaryField::setCellCentreState
(
    dgCompressibleBoundaryState& state
) const
{
    const auto& face = *T_.gaussFields()[state.cellID].faceField()
        .faces()[state.faceLocalID];
    const vector delta = face.physicGaussPoints()[state.localGauss]
        - dgMesh_.cells()[state.cellID]->centre();
    const scalar normalDistance = delta & state.n;
    if (!(normalDistance > scalar(0)) || !std::isfinite(normalDistance))
    {
        FatalErrorInFunction
            << "Non-positive centroid-to-wall normal distance in cell "
            << state.cellID << ", face " << state.faceLocalID
            << ", Gauss point " << state.localGauss << abort(FatalError);
    }
    state.normalDeltaCoeff = scalar(1)/normalDistance;
    state.tangentialDelta = delta - normalDistance*state.n;
    scalar rho;
    thermo_.calcCellCentreState
    (
        state.cellID, rho, state.centreVelocity,
        state.centreTemperature, state.centrePressure
    );
    state.useCellCentre = true;
}


#include "uSlipTJump_test_UpdateConservativeFieldStatesI.H"
#include "uSlipTJump_test_UpdatePrimitiveFieldStatesI.H"

void dgCompressibleUSlipTJump_test_BoundaryField::checkPatchType() const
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

    // Validate the geometry on the host before either CPU or GPU updates.
    for (label patchFaceI = 0; patchFaceI < patch_.size(); ++patchFaceI)
    {
        const label faceI = patch_.patch().start() + patchFaceI;
        const dgGeomFace& face = *dgMesh_.faces()[faceI];
        const point centre = dgMesh_.cells()[face.ownerId()]->centre();
        const auto& points = face.physicGaussPoints();
        forAll(points, g)
        {
            const scalar h = (points[g] - centre) & face.normal();
            if (!(h > scalar(0)) || !std::isfinite(h))
            {
                FatalErrorInFunction
                    << "Invalid centroid-to-wall normal distance on patch "
                    << patch_.name() << ", face " << patchFaceI
                    << ", Gauss point " << g << abort(FatalError);
            }
        }
    }
}

} // End namespace Foam

// ************************************************************************* //
