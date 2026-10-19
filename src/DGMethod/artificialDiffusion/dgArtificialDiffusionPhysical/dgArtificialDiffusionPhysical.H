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
    Foam::dgArtificialDiffusionPhysical

Description
    Cellwise physical artificial viscosity using dilatation and optional Ducros filtering.

SourceFiles
    dgArtificialDiffusionPhysical.C
    dgPhysicalDiffusionUpdate.C
    dgPhysicalDiffusionDeltaT.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgArtificialDiffusionPhysical_H
#define Foam_dgArtificialDiffusionPhysical_H

#include "IOdictionary.H"
#include "dgField.H"
#include "volFields.H"
#include "physicalDiffusionMath.H"

namespace Foam
{
class dgThermoConservative;

/**
 * \class Foam::dgArtificialDiffusionPhysical
 * \brief Physical shock viscosity kept separate from molecular transport.
 *
 * Uses the maximum pointwise dilatation viscosity over each cell and its
 * interior face traces. The resulting nonnegative cell constant is shared
 * through Gauss traces on CPU, without allocating modal DoFs. Sensor and Ducros
 * diagnostic fields report independent cell maxima. Molecular coefficients
 * used by slip/jump and Franz-Durst self diffusion are never modified.
 *
 * The initial implementation supports Dilatation and constantCp; modal
 * sensing and C0 smoothing are separate future extensions.
 */
class dgArtificialDiffusionPhysical
{
    /** DG geometry; the cached length scale assumes a fixed mesh. */
    const dgGeomMesh& mesh_;
    /** Selected thermodynamics and molecular transport fields. */
    const dgThermoConservative& thermo_;
    /** Optional unregistered reader, avoiding a duplicate dgOptions registry entry. */
    IOdictionary options_;
    /** True only for enabled artificialDiffusion/type Physical. */
    bool enabled_;
    /** Print global coefficient maxima when updating the model. */
    bool report_;
    /** Validated coefficients shared with the GPU implementation. */
    physicalDiffusionCoeffs coeffs_;
    /** Shortest cell edge divided by max(p,1). */
    List<scalar> hOverP_;
    /** CPU-only Gauss traces of the cellwise dynamic viscosity; no modal DoFs. */
    autoPtr<dgField<scalar>> muAV_;
    /** Cellwise dynamic viscosity output, also used for GPU downloads. */
    autoPtr<volScalarField> viscosity_;
    /** Cell maxima of the dimensionless compression sensor. */
    autoPtr<volScalarField> sensor_;
    /** Cell maxima of the Ducros factor. */
    autoPtr<volScalarField> ducros_;

public:
    /**
     * \brief Read the optional Physical model and allocate enabled fields.
     * \param deviceOnly Allocate output fields without CPU Gauss traces.
     */
    dgArtificialDiffusionPhysical
    (
        const dgGeomMesh& mesh,
        const dgThermoConservative& thermo,
        const bool deviceOnly = false
    );

    /** Return whether this model contributes physical shock viscosity. */
    bool enabled() const { return enabled_; }
    /** Return the shared CPU/GPU coefficients. */
    const physicalDiffusionCoeffs& coeffs() const { return coeffs_; }
    /** Return fixed cell length scales for device upload. */
    const List<scalar>& hOverP() const { return hOverP_; }
    /** Return the Gauss viscosity field of an enabled CPU model. */
    const dgField<scalar>& muAV() const { return muAV_(); }

    /** Recompute the coefficient from current stage-consistent CPU fields. */
    void update
    (
        const dgField<scalar>& rho,
        const dgField<vector>& U,
        const dgField<scalar>& a,
        const dgField<tensor>& gradU
    );

    /**
     * \brief Accept cell results; update CPU traces only when they are allocated.
     * \param values Interleaved muAV, maximum sensor, maximum Ducros per cell.
     */
    void setCellResults(const List<scalar>& values);

    /** Return an explicit diffusion limit including both sides of every face. */
    scalar diffusiveDeltaT(const label cellI, const dgField<scalar>& rho) const;
};

} // End namespace Foam
#endif

// ************************************************************************* //
