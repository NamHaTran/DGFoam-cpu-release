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
#include "addToRunTimeSelectionTable.H"

namespace Foam
{

defineTypeNameAndDebug(dgCompressibleIsothermoWallBoundaryField, 0);
addToRunTimeSelectionTable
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
    UWall_(dict.lookupOrDefault<vector>("Uwall", vector::zero)),
    rhoBC_(Zero),
    rhoUBC_(Zero),
    EBC_(Zero)
{}


void dgCompressibleIsothermoWallBoundaryField::prepare
(
    const label cellID,
    const label,
    const label,
    const vector&,
    const scalar,
    const vector&,
    const scalar
) const
{
    const scalar rhoMean =
        max(thermo_.rho().dof()[cellID].dof()[0], scalar(SMALL));
    const vector UMean = thermo_.rhoU().dof()[cellID].dof()[0]/rhoMean;
    const scalar heMean =
        thermo_.E().dof()[cellID].dof()[0]/rhoMean - 0.5*magSqr(UMean);
    const scalar pMean =
        thermo_.calcPressureFromRhoHe(cellID, rhoMean, heMean);
    const scalar pBC = pMean;
    const scalar TBC = TWall_;

    rhoBC_ = thermo_.eos().calcRhoFromPT(pBC, TBC);
    rhoUBC_ = rhoBC_*UWall_;

    const scalar heBC = thermo_.calcHeFromRhoT(rhoBC_, TBC);
    const scalar kineticEnergyBC = 0.5*magSqr(rhoUBC_)/rhoBC_;

    if (thermo_.heIsInternalEnergy())
    {
        EBC_ = rhoBC_*heBC + kineticEnergyBC;
    }
    else
    {
        EBC_ = rhoBC_*heBC - pBC + kineticEnergyBC;
    }
}

#include "isothermoWallUpdateConservativeFieldStatesI.H"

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
