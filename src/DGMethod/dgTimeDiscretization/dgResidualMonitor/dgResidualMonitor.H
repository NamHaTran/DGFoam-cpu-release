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
    Foam::dgResidualMonitor

Description
    Shared CPU/GPU convergence monitor for conservative DG residuals.

SourceFiles
    dgResidualMonitor.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgResidualMonitor_H
#define Foam_dgResidualMonitor_H

#include "Time.H"
#include "IOdictionary.H"
#include "OFstream.H"
#include "wordList.H"

namespace Foam
{

/**
 * \class Foam::dgResidualMonitor
 * \brief Normalize mass-weighted residuals and check steady convergence.
 *
 * \details
 * Each conservative component has its own reference, frozen after five
 * samples. A zero reference is initialized by the first nonzero sample.
 * Convergence requires twenty consecutive post-warmup samples below all
 * configured tolerances. Printing does not update the monitor state.
 * Restart restores the consecutive count when component tolerances match.
 */
class dgResidualMonitor
{
    /** Runtime used for sample labels and persistent monitor state. */
    Time& runTime_;

    /** Scalar or per-component vector tolerances from system/dgSolution. */
    dictionary tolerances_;

    /** Restart data written with the registered solution fields. */
    IOdictionary state_;

    /** Names of monitored conservative components. */
    wordList names_;

    /** Frozen normalization references and current residual values. */
    List<scalar> reference_, absolute_, normalized_;

    /** Components selected by the solution-control tolerances. */
    List<bool> controlled_;

    /** Number of residual samples, including the warmup samples. */
    label samples_;

    /** Number of consecutive accepted post-warmup samples. */
    label consecutive_;

    /** Whether at least one monitored field has a configured tolerance. */
    bool configured_;

    /** Whether the latest sample was part of reference warmup. */
    bool warmup_;

    /** Whether the required consecutive samples have passed. */
    bool converged_;

    /** Master-only history containing normalized residuals and run times. */
    autoPtr<OFstream> history_;

    /** Master-only history containing raw residuals and run times. */
    autoPtr<OFstream> rawHistory_;

    /** Whether residual samples are written to disk. */
    bool historyEnabled_;

public:
    /** \brief Read solution control and optional saved references. */
    dgResidualMonitor(Time& runTime, const objectRegistry& registry);

    /**
     * \brief Consume one globally reduced stage-zero residual sample.
     * \param names Scalar field names or vector names expanded with x, y, z
     * \param fields Original field names used for tolerance lookup
     * \param absolute Mass-weighted RMS residuals over the entire domain
     */
    void update
    (
        const wordList& names,
        const wordList& fields,
        const List<scalar>& absolute
    );

    /** \brief Print the last sample without modifying references. */
    void write(Ostream& os) const;

    /** \brief Enable or suppress per-step residual history output. */
    void setHistoryEnabled(const bool enabled) { historyEnabled_ = enabled; }

    /** \brief Whether the sampled solution meets the stopping criterion. */
    bool converged() const { return converged_; }
};

} // End namespace Foam
#endif

// ************************************************************************* //
