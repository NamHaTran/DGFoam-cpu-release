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
    CPU time-loop reporting, convergence and output control.

SourceFiles
    dgCompressibleRunControl.C
    dgCompressibleRunControlI.H

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgCompressibleRunControl_H
#define Foam_dgCompressibleRunControl_H

#include "dgCompressibleSystem.H"
#include "PIDReport.H"

namespace Foam
{

/**
 * \class Foam::dgCompressibleRunControl
 * \brief Keep reporting, convergence and output policy outside user equations.
 *
 * \details
 * Preserves the existing Time::run/function-object ordering, PID windows,
 * residual monitoring, final writes and quiet-mode behavior.
 */
class dgCompressibleRunControl
{
    /** Caller-owned solver managers and state. */
    dgCompressibleSystem& system_;
    /** Original wall-clock performance reporter. */
    PIDReport pidReport_;

public:

    /** Construct reporting after the initial CFL/LTS estimate. */
    dgCompressibleRunControl(dgCompressibleSystem& system, const word& solver);
    /** Test the time loop, begin timing, increment time and print step data. */
    bool loop();
    /** Select the next explicit stage with the existing time driver. */
    bool nextStage() { return system_.timeDiscretization().loop(); }
    /** Sample/report residuals and return the existing convergence decision. */
    bool updateResiduals();
    /** Prepare output, handle convergence, update CFL and finish reporting. */
    template<class Stage, class Equations>
    void finishStep(Stage& stage, Equations& equations);
    /** Finalize reporting and print the original end message. */
    void finalize();

    dgCompressibleRunControl(const dgCompressibleRunControl&) = delete;
    void operator=(const dgCompressibleRunControl&) = delete;
};

} // End namespace Foam

#include "dgCompressibleRunControlI.H"

#endif

// ************************************************************************* //
