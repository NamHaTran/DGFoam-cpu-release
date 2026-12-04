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


Class
    Foam::conservativeResidualMonitor

Description
    Restartable raw and normalized conservative spatial residual monitoring.

SourceFiles
    conservativeResidualMonitor.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_conservativeResidualMonitor_H
#define Foam_conservativeResidualMonitor_H

#include "FixedList.H"
#include "IOdictionary.H"
#include "OFstream.H"
#include "fvMesh.H"
#include "volFields.H"
#include "Time.H"

namespace Foam
{

/**
 * \class Foam::conservativeResidualMonitor
 * \brief Report volume-weighted RMS spatial residuals of conservative fields.
 *
 * \details
 * Samples rho, rhoUx, rhoUy, rhoUz and rhoE before the time update. Each
 * component is normalized by its maximum over the first five samples, then
 * the reference is frozen. A zero reference is initialized on the first
 * nonzero sample. References and sample count persist across restarts.
 * This monitor reports steady spatial imbalance; it does not stop the solver.
 */
class conservativeResidualMonitor
{
    /** Runtime providing output paths, timing and automatic state writes. */
    Time& runTime_;

    /** Restartable component order, references and number of samples. */
    IOdictionary state_;

    /** Independent frozen reference for each conservative component. */
    FixedList<scalar, 5> reference_;

    /** Number of consumed samples, including the five warmup samples. */
    label samples_;

    /** Master-only residual history stream. */
    autoPtr<OFstream> history_;

    /** \brief Disallow copying the registered state and output stream. */
    conservativeResidualMonitor(const conservativeResidualMonitor&) = delete;

    /** \brief Disallow assignment of the registered state and output stream. */
    void operator=(const conservativeResidualMonitor&) = delete;

public:

    /**
     * \brief Construct the monitor and restore available normalization state.
     * \param runTime Solver runtime
     * \param mesh Registry for the automatically written restart dictionary
     */
    conservativeResidualMonitor(Time& runTime, const fvMesh& mesh);

    /**
     * \brief Reduce and report a spatial residual sample over all MPI ranks.
     * \param massRhs Density RHS per unit volume, without the time derivative
     * \param momentumRhs Momentum RHS per unit volume
     * \param energyRhs Total-energy RHS per unit volume
     *
     * All arguments must correspond to the same input state and mesh.
     */
    void sample
    (
        const volScalarField& massRhs,
        const volVectorField& momentumRhs,
        const volScalarField& energyRhs
    );
};

} // End namespace Foam

#endif

// ************************************************************************* //
