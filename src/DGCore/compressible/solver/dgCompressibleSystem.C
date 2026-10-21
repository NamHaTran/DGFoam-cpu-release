/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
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

#include "dgCompressibleSystem.H"

namespace Foam
{

dgCompressibleSystem::dgCompressibleSystem
(
    Time& runTime,
    fvMesh& mesh,
    dgGeomMesh& dgMesh,
    dgCompressibleStateContext& state,
    dgThermoConservative& thermo,
    dgCompressibleBoundaryManager& boundary,
    const uniformDimensionedVectorField& gravity
)
:
    runTime_(runTime),
    mesh_(mesh),
    dgMesh_(dgMesh),
    stateFields_(state),
    thermo_(thermo),
    boundary_(boundary),
    gravity_(gravity),
    dgSchemesDict_
    (
        IOobject
        (
            "dgSchemes",
            runTime.system(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    artificialDiffNonSmooth_
    (
        dgMesh,
        state.conservative.rho(),
        state.primitive.U(),
        state.thermophysical.a()
    ),
    physicalDiffusion_(dgMesh, thermo),
    fluxSolverMgr_(dgSchemesDict_, dgMesh),
    limiterMgr_(dgMesh),
    timeDisc_(dgSchemesDict_, runTime, dgMesh),
    massProjection_()
{
    timeDisc_.registerFields(state.conservative);

    massProjection_.reset(new dgMassProjection(dgMesh));
    massProjection_->registerFields(state.conservativeGrad);

    timeDisc_.writeInfo(Info);
    massProjection_->writeInfo(Info);
    artificialDiffNonSmooth_.writeInfo(Info);
    limiterMgr_.listLimiters(Info);
}

} // End namespace Foam

// ************************************************************************* //
