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
    Foam::dgCompressibleSystem

Description
    Numerical managers and dependencies for the CPU compressible solver.

SourceFiles
    dgCompressibleSystem.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgCompressibleSystem_H
#define Foam_dgCompressibleSystem_H

#include "DGGenerals.H"
#include "DGCompressible.H"

namespace Foam
{

class dgCompressibleStage;

/**
 * \class Foam::dgCompressibleSystem
 * \brief Own numerical managers for one compressible DG solver.
 *
 * \details
 * Fields, thermo, boundary models, mesh and time remain owned by the caller.
 * Their registry lifetime and construction order are unchanged. This object
 * owns the numerical dictionaries, diffusion models, flux/limiter managers,
 * time discretization and auxiliary projection used by the stage interfaces.
 */
class dgCompressibleSystem
{
    /** OpenFOAM time database, referenced but not owned. */
    Time& runTime_;
    /** Finite-volume mesh, referenced but not owned. */
    fvMesh& mesh_;
    /** DG geometry, referenced but not owned. */
    dgGeomMesh& dgMesh_;
    /** Existing non-owning field contexts. */
    dgCompressibleStateContext& stateFields_;
    /** Conservative thermo model, referenced but not owned. */
    dgThermoConservative& thermo_;
    /** Physical boundary manager, referenced but not owned. */
    dgCompressibleBoundaryManager& boundary_;
    /** Gravity source data, referenced but not owned. */
    const uniformDimensionedVectorField& gravity_;

    /** Runtime numerical choices. */
    IOdictionary dgSchemesDict_;
    /** Non-smooth diffusion, created before numerical flux selection. */
    dgArtificialDiffusionNonSmooth artificialDiffNonSmooth_;
    /** Physical diffusion model. */
    dgArtificialDiffusionPhysical physicalDiffusion_;
    /** Runtime numerical flux manager. */
    dgFluxSolverManager fluxSolverMgr_;
    /** Ordered nonlinear limiters. */
    dgLimiterManager limiterMgr_;
    /** Explicit stage state and residual storage. */
    dgTimeDiscretization timeDisc_;
    /** Auxiliary projection, created after conservative field registration. */
    autoPtr<dgMassProjection> massProjection_;

public:

    /** Construct managers in the original solver initialization order. */
    dgCompressibleSystem
    (
        Time& runTime,
        fvMesh& mesh,
        dgGeomMesh& dgMesh,
        dgCompressibleStateContext& state,
        dgThermoConservative& thermo,
        dgCompressibleBoundaryManager& boundary,
        const uniformDimensionedVectorField& gravity
    );

    /** Return the existing explicit time-discretization driver. */
    dgTimeDiscretization& timeDiscretization() { return timeDisc_; }

    /** Return time database without transferring ownership. */
    Time& runTime() { return runTime_; }

    /** Return host mesh without transferring ownership. */
    fvMesh& mesh() { return mesh_; }

    /** Return dg geometry without transferring ownership. */
    dgGeomMesh& dgMesh() { return dgMesh_; }

    /** Return non-owning field contexts without transferring ownership. */
    dgCompressibleStateContext& state() { return stateFields_; }

    /** Return conservative thermo model without transferring ownership. */
    dgThermoConservative& thermo() { return thermo_; }

    /** Return physical boundary manager without transferring ownership. */
    dgCompressibleBoundaryManager& boundary() { return boundary_; }

    /** Return gravity source data without transferring ownership. */
    const uniformDimensionedVectorField& gravity() { return gravity_; }

    /** Return numerical flux manager without transferring ownership. */
    dgFluxSolverManager& fluxSolvers() { return fluxSolverMgr_; }

    /** Return ordered limiter manager without transferring ownership. */
    dgLimiterManager& limiters() { return limiterMgr_; }

    /** Return auxiliary projection manager without transferring ownership. */
    dgMassProjection& projection() { return massProjection_(); }

    /** Return non-smooth diffusion model without transferring ownership. */
    dgArtificialDiffusionNonSmooth& artificialDiffusion()
    {
        return artificialDiffNonSmooth_;
    }

    /** Return physical diffusion model without transferring ownership. */
    dgArtificialDiffusionPhysical& physicalDiffusion() { return physicalDiffusion_; }

    dgCompressibleSystem(const dgCompressibleSystem&) = delete;
    void operator=(const dgCompressibleSystem&) = delete;
};

} // End namespace Foam

#endif

// ************************************************************************* //
