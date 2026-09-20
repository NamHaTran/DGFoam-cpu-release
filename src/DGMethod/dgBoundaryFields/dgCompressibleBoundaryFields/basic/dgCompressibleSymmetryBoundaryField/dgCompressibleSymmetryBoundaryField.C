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

#include "dgCompressibleSymmetryBoundaryField.H"
#include "dgThermoConservative.H"
#include "dgField.H"
#include "GaussField.H"
#include "unitConversion.H"

namespace Foam
{

// * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * * //

defineTypeNameAndDebug(dgCompressibleSymmetryBoundaryField, 0);
DGF_ADD_TO_RUNTIME_SELECTION_AND_MODEL_ID_TABLE
(
    dgCompressibleBoundaryField,
    dgCompressibleSymmetryBoundaryField,
    dictionary,
    dgCompressibleBoundaryFamily
);


// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

dgCompressibleSymmetryBoundaryField::dgCompressibleSymmetryBoundaryField
(
    const fvPatch& patch,
    const dgGeomMesh& dgMesh,
    const dgThermoConservative& thermo,
    const dictionary& dict
)
:
    dgCompressibleBoundaryField(patch, dgMesh, thermo, dict),
    weakEnforce_(dict.lookupOrDefault<bool>("weakEnforce", false)),
    anglTolDeg_(weakEnforce_ ? dict.get<scalar>("anglTolDeg") : scalar(0))
{
    if (anglTolDeg_ < 0 || anglTolDeg_ > 90)
    {
        FatalErrorInFunction
            << "anglTolDeg must be between 0 and 90 degrees for patch "
            << patch.name() << exit(FatalError);
    }
}

// * * * * * * * * * * * * * *  Member Functions * * * * * * * * * * * * * * //

bool dgCompressibleSymmetryBoundaryField::useWeakGhostState
(
    const vector& n,
    const vector& rhoUMinus
) const
{
    const scalar momentum = mag(rhoUMinus);

    return weakEnforce_
        && momentum > scalar(0)
        && mag(n & rhoUMinus)/momentum
            <= Foam::sin(degToRad(anglTolDeg_));
}


const vector& dgCompressibleSymmetryBoundaryField::interiorMomentum
(
    const label cellID,
    const label faceLocalID,
    const label localGauss
) const
{
    return thermo_.rhoU().gaussFields()[cellID].faceField().minusValueOnFace
    (
        faceLocalID,
        localGauss
    );
}


// Assemble the state and gradient implementations inside namespace Foam.
#include "compressibleSymmetryUpdateConservativeFieldStatesI.H"
#include "compressibleSymmetryUpdateAdditionalFieldStatesI.H"
#include "compressibleSymmetryUpdatePrimitiveFieldStatesI.H"

void dgCompressibleSymmetryBoundaryField::checkPatchType() const
{
    // Symmetry states require the matching geometric patch type.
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
