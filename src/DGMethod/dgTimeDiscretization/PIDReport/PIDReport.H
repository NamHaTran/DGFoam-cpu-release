/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | www.openfoam.com
   \\  /    A nd           |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2024 OpenCFD Ltd.
    Copyright (C) 2026 Ha Nam Tran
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
    Foam::PIDReport

Description
    Reports the DG performance index for a measured time-step window.

SourceFiles
    PIDReport.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_PIDReport_H
#define Foam_PIDReport_H

#include "Time.H"
#include "dgGeomMesh.H"
#include "word.H"
#include "fileName.H"
#include "Switch.H"
#include <chrono>

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class PIDReport Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::PIDReport
 * \brief Collect and write one performance-index row per benchmark window.
 *
 * \details
 * The optional \c performanceReport block in \c controlDict selects a
 * warmup and measurement window. The spatial DOF count excludes equation
 * components, following the FLEXI performance-index convention.
 */
class PIDReport
{
    const Time& runTime_;
    bool enabled_;
    label warmupSteps_;
    label targetSteps_;
    label nEq_;
    label polynomialOrder_;
    word solver_;
    word scheme_;
    fileName outputFile_;
    label nCells_;
    label nDofs_;
    label minLocalDofs_;
    label maxLocalDofs_;
    label nStages_;
    label measuredSteps_;
    label completedSteps_;
    bool measuring_;
    bool reported_;
    scalar deviceTime_;
    scalar lastCompletedElapsed_;
    std::chrono::steady_clock::time_point start_;

    /** \brief Reduce elapsed rank times and append the final report. */
    void finish();

public:
    /** \brief Read settings and collect global mesh statistics. */
    PIDReport
    (
        const Time& runTime,
        const dgGeomMesh& mesh,
        const word& solver,
        const word& scheme,
        label nStages,
        label defaultNEq = 5
    );

    /** \brief Return whether benchmark output suppression is active. */
    bool quiet() const { return enabled_ && !reported_; }

    /** \brief Return whether the benchmark is configured. */
    bool enabled() const { return enabled_; }

    /** \brief Return whether the measurement window has started. */
    bool measuring() const { return measuring_ && !reported_; }

    /** \brief Start timing after warmup, before the next complete step. */
    void beginStep();

    /** \brief Count a completed step and report when the window ends. */
    void endStep();

    /** \brief Add a device-measured step duration transferred to the host. */
    void recordDeviceStep(const scalar seconds) { deviceTime_ += seconds; }

    /** \brief Report a partial window if the solver ends early. */
    void finalize();
};

} // End namespace Foam

#endif
