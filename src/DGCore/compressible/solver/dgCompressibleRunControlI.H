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

Class
    Foam::dgCompressibleRunControl

Description
    CPU end-of-step reporting and output templates.

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgCompressibleRunControlI_H
#define Foam_dgCompressibleRunControlI_H

namespace Foam
{

template<class Stage, class Equations>
void dgCompressibleRunControl::finishStep(Stage& stage, Equations& equations)
{
    auto& runTime = system_.runTime();
    auto& timeDisc = system_.timeDiscretization();
    stage.prepareOutput(equations);

    if (timeDisc.converged())
    {
        pidReport_.finalize();
        Info<< "DG solution converged; writing final state and stopping"
            << nl;
        if (!runTime.writeAndEnd())
        {
            FatalErrorInFunction << "Failed to write converged solution"
                << exit(FatalError);
        }
        return;
    }

    timeDisc.reset();
    stage.updateDeltaT(equations);
    pidReport_.endStep();

    if (!pidReport_.quiet())
    {
        runTime.write();
        runTime.printExecutionTime(Info);
    }
}

} // End namespace Foam

#endif

// ************************************************************************* //
