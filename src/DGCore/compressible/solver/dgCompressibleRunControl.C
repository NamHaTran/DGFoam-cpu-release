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

#include "dgCompressibleRunControl.H"

namespace Foam
{

dgCompressibleRunControl::dgCompressibleRunControl
(
    dgCompressibleSystem& system,
    const word& solver
)
:
    system_(system),
    pidReport_
    (
        system.runTime(), system.dgMesh(), solver,
        system.timeDiscretization().schemeType(),
        system.timeDiscretization().nStages()
    )
{}


bool dgCompressibleRunControl::loop()
{
    auto& runTime = system_.runTime();
    auto& timeDisc = system_.timeDiscretization();
    if (!runTime.run()) return false;

    pidReport_.beginStep();
    timeDisc.residualMonitor().setHistoryEnabled(!pidReport_.quiet());
    ++runTime;

    if (!pidReport_.quiet())
    {
        Info<< "Time = " << runTime.timeName() << nl
            << "deltaT = " << runTime.deltaTValue() << nl << endl;
    }
    return true;
}


bool dgCompressibleRunControl::updateResiduals()
{
    auto& timeDisc = system_.timeDiscretization();
    timeDisc.updateResiduals();
    if (!pidReport_.quiet()) timeDisc.writeResiduals(Info);
    return timeDisc.converged();
}


void dgCompressibleRunControl::finalize()
{
    pidReport_.finalize();
    Info<< "End\n" << endl;
}

} // End namespace Foam

// ************************************************************************* //
