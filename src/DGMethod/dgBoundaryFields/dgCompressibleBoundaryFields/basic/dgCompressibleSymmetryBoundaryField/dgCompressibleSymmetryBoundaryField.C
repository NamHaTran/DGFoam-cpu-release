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
    dgCompressibleBoundaryField(patch, dgMesh, thermo, dict),
    weakEnforcement_
    (
        dict.lookupOrDefault<bool>("weakEnforcement", false)
    ),
    weakEnforcementTangentialAngleTolDeg_
    (
        dict.lookupOrDefault<scalar>
        (
            "weakEnforcementTangentialAngleTolDeg",
            5.0
        )
    ),
    weakEnforcementTangentialMinSpeed_
    (
        dict.lookupOrDefault<scalar>
        (
            "weakEnforcementTangentialMinSpeed",
            1e-6
        )
    )
{
    weakEnforcementTangentialAngleTolDeg_ =
        min(max(weakEnforcementTangentialAngleTolDeg_, scalar(0)), scalar(90));
    weakEnforcementTangentialMinSpeed_ =
        max(weakEnforcementTangentialMinSpeed_, scalar(0));
}


void dgCompressibleSymmetryBoundaryField::updateConservativeGhostState
(
    const label,
    const label,
    const label,
    const vector& n,
    const scalar rhoMinus,
    const vector& rhoUMinus,
    const scalar EMinus,
    scalar& rhoPlus,
    vector& rhoUPlus,
    scalar& EPlus
) const
{
    rhoPlus  = rhoMinus;
    rhoUPlus = rhoUMinus;

    const scalar rhoMinusSafe = max(rhoMinus, SMALL);
    const vector UMinus = rhoUMinus/rhoMinusSafe;
    const scalar magUMinus = mag(UMinus);
    const scalar cosTheta =
        magUMinus > weakEnforcementTangentialMinSpeed_
      ? min(mag(n & UMinus)/magUMinus, scalar(1))
      : scalar(1);
    const scalar tangentialCosTol =
        Foam::sin
        (
            weakEnforcementTangentialAngleTolDeg_*constant::mathematical::pi
           /scalar(180)
        );
    const bool useWeakEnforcement =
        weakEnforcement_
     && magUMinus > weakEnforcementTangentialMinSpeed_
     && cosTheta <= tangentialCosTol;

    if (useWeakEnforcement)
    {
        rhoUPlus -= (n & rhoUMinus)*n;
    }
    else
    {
        rhoUPlus -= 2.0*(n & rhoUMinus)*n;
    }

    EPlus    = EMinus;
}


void dgCompressibleSymmetryBoundaryField::updatePrimitiveBCValue
(
    const label,
    const label,
    const label,
    const vector& n,
    const scalar rhoMinus,
    const vector& rhoUMinus,
    const scalar EMinus,
    scalar& rhoBC,
    vector& rhoUBC,
    scalar& EBC
) const
{
    rhoBC  = rhoMinus;
    rhoUBC = rhoUMinus - (n & rhoUMinus)*n;
    EBC    = EMinus;
}


void dgCompressibleSymmetryBoundaryField::updateAdditionalState
(
    const word&,
    const label,
    const label,
    const label,
    const vector&,
    const scalar& minus,
    scalar& plus,
    scalar& mid
) const
{
    plus = minus;
    mid = minus;
}


void dgCompressibleSymmetryBoundaryField::updateAdditionalState
(
    const word&,
    const label,
    const label,
    const label,
    const vector& n,
    const vector& minus,
    vector& plus,
    vector& mid
) const
{
    plus = minus - 2.0*(n & minus)*n;
    mid = 0.5*(minus + plus);
}


void dgCompressibleSymmetryBoundaryField::updateAdditionalState
(
    const word&,
    const label,
    const label,
    const label,
    const vector& n,
    const tensor& minus,
    tensor& plus,
    tensor& mid
) const
{
    const tensor reflection(tensor::I - 2.0*sqr(n));
    plus = reflection & minus & reflection;
    mid = 0.5*(minus + plus);
}


void dgCompressibleSymmetryBoundaryField::correctFlux
(
    const label,
    const label,
    const label,
    const vector& n,
    vector& flux
) const
{
    if (thermo_.selfDiffusion())
    {
        flux -= (flux & n)*n;
    }
}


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
