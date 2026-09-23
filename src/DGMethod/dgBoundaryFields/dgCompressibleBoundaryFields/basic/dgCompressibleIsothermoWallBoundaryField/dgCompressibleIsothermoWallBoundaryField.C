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

#include "dgCompressibleIsothermoWallBoundaryField.H"
#include "dgThermoConservative.H"

namespace Foam
{

defineTypeNameAndDebug(dgCompressibleIsothermoWallBoundaryField, 0);
DGF_REGISTER_MODEL
(
    dgCompressibleBoundaryField,
    dgCompressibleIsothermoWallBoundaryField,
    dictionary
);

dgCompressibleIsothermoWallBoundaryField::
dgCompressibleIsothermoWallBoundaryField
(
    const fvPatch& patch,
    const dgGeomMesh& dgMesh,
    const dgThermoConservative& thermo,
    const dictionary& dict
)
:
    dgCompressibleBoundaryField(patch, dgMesh, thermo, dict),
    TWall_(dict.get<scalar>("TValue")),
    UWall_(dict.lookupOrDefault<vector>("Uwall", vector::zero))
{}


#include "isothermoWallUpdateConservativeFieldStatesI.H"

namespace
{
template<class GradUType>
void assignIsothermoWallPrimitiveGradient
(
    const vector& n,
    const vector& gradRhoMinus,
    const GradUType& gradUMinus,
    const vector& gradTMinus,
    const vector& gradPMinus,
    vector& gradRho,
    GradUType& gradU,
    vector& gradT,
    vector& gradP,
    const bool ghost
)
{
    gradRho =
        gradRhoMinus
      - (ghost ? scalar(2) : scalar(1))*(n & gradRhoMinus)*n;
    gradU = gradUMinus;
    gradT = gradTMinus;
    gradP = gradPMinus;
}
}

#define FOAM_ISOTHERMO_WALL_PRIMITIVE_GRADIENT_STATE(Type) \
void dgCompressibleIsothermoWallBoundaryField::updatePrimitiveGradientGhostState \
( \
    const label, const label, const label, const vector& n, \
    const vector& gradRhoMinus, const Type& gradUMinus, \
    const vector& gradTMinus, const vector& gradPMinus, \
    vector& gradRhoPlus, Type& gradUPlus, vector& gradTPlus, vector& gradPPlus \
) const \
{ \
    assignIsothermoWallPrimitiveGradient \
    ( \
        n, gradRhoMinus, gradUMinus, gradTMinus, gradPMinus, \
        gradRhoPlus, gradUPlus, gradTPlus, gradPPlus, true \
    ); \
} \
void dgCompressibleIsothermoWallBoundaryField::updatePrimitiveGradientBCValue \
( \
    const label, const label, const label, const vector& n, \
    const vector& gradRhoMinus, const Type& gradUMinus, \
    const vector& gradTMinus, const vector& gradPMinus, \
    vector& gradRhoBC, Type& gradUBC, vector& gradTBC, vector& gradPBC \
) const \
{ \
    assignIsothermoWallPrimitiveGradient \
    ( \
        n, gradRhoMinus, gradUMinus, gradTMinus, gradPMinus, \
        gradRhoBC, gradUBC, gradTBC, gradPBC, false \
    ); \
}

FOAM_ISOTHERMO_WALL_PRIMITIVE_GRADIENT_STATE(tensor)
FOAM_ISOTHERMO_WALL_PRIMITIVE_GRADIENT_STATE(symmTensor)
FOAM_ISOTHERMO_WALL_PRIMITIVE_GRADIENT_STATE(sphericalTensor)

#undef FOAM_ISOTHERMO_WALL_PRIMITIVE_GRADIENT_STATE

void dgCompressibleIsothermoWallBoundaryField::checkPatchType() const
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
