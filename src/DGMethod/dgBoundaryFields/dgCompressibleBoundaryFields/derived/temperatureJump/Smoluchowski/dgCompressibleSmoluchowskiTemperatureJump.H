/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | www.openfoam.com
    \\  /    A nd           |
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

#ifndef Foam_dgCompressibleSmoluchowskiTemperatureJump_H
#define Foam_dgCompressibleSmoluchowskiTemperatureJump_H

#include "dgCompressibleTemperatureJumpModel.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
          Class dgCompressibleSmoluchowskiTemperatureJump Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::dgCompressibleSmoluchowskiTemperatureJump
 * \brief Smoluchowski temperature-jump model for rarefied wall boundaries.
 *
 * \details
 * The model uses the Smoluchowski jump length to correct the wall-normal
 * temperature gradient. The length depends on viscosity, pressure, Prandtl
 * number, heat-capacity ratio and accommodation coefficient.
 */
class dgCompressibleSmoluchowskiTemperatureJump
:
    public dgCompressibleTemperatureJumpModel
{
private:

    /// Thermal accommodation coefficient.
    scalar accommodationCoeff_;

    /// Constant heat-capacity ratio used when \c useThermoGamma_ is false.
    scalar gamma_;

    /// Use thermodynamic Cp/Cv for gamma when enabled.
    bool useThermoGamma_;

public:

    /// Run-time type name.
    TypeName("Smoluchowski");

    /// Construct from the patch, mesh, thermo model and coefficient dictionary.
    dgCompressibleSmoluchowskiTemperatureJump
    (
        const fvPatch& patch,
        const dgGeomMesh& dgMesh,
        const dgThermoConservative& thermo,
        const dictionary& dict
    );

    /**
     * \brief Compute the local Smoluchowski temperature-jump length.
     *
     * \param state Boundary state containing the cell and boundary
     *     temperature.
     * \return Coefficient multiplying the wall-normal temperature gradient.
     */
    virtual scalar jumpLength
    (
        const dgCompressibleBoundaryState& state
    ) const override;

    /**
     * \brief Solve the Smoluchowski wall-normal temperature gradient.
     *
     * \param state Boundary state containing the cell and boundary
     *     temperature.
     * \param Twall Prescribed wall temperature.
     * \param snGradT Wall-normal temperature gradient when valid.
     * \return True when the jump length permits a gradient correction.
     */
    virtual bool calcSnGradT
    (
        const dgCompressibleBoundaryState& state,
        const scalar Twall,
        scalar& snGradT
    ) const override;

    /**
     * \brief Calculate the Smoluchowski-corrected temperature gradient.
     *
     * \param state Boundary state with the interior temperature gradient.
     * \param Twall Prescribed wall temperature.
     * \param gradTBC Corrected temperature gradient when valid.
     * \return True when the jump length permits a gradient correction.
     */
    virtual bool calcGradT
    (
        const dgCompressibleBoundaryState& state,
        const scalar Twall,
        vector& gradTBC
    ) const override;

    /**
     * \brief Solve the gas temperature at the wall using a finite difference.
     *
     * \details
     * Uses snGradT = normalDeltaCoeff*(TJump - TReference). With centroid
     * data, TReference = Tcentre + gradTMinus dot tangentialDelta and the
     * coefficient is the inverse centroid-to-Gauss-point normal distance.
     * Otherwise TReference is reconstructed from the conservative means.
     * Surface properties and pressure follow jumpLength(state).
     *
     * \param state Boundary state with a positive normalDeltaCoeff.
     * \param Twall Prescribed wall temperature.
     * \return Gas temperature at the boundary, not the temperature difference.
     */
    virtual scalar calcTJump
    (
        const dgCompressibleBoundaryState& state,
        const scalar Twall
    ) const override;

    virtual void writeGpuConfig
    (
        dgDeviceCompressibleTemperatureJumpConfig& config
    ) const override;
};

} // End namespace Foam

#endif

// ************************************************************************* //
