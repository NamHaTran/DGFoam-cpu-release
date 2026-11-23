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

#ifndef Foam_dgCompressibleMaxwellVelocitySlip_H
#define Foam_dgCompressibleMaxwellVelocitySlip_H

#include "Switch.H"
#include "dgCompressibleVelocitySlipModel.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
              Class dgCompressibleMaxwellVelocitySlip Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::dgCompressibleMaxwellVelocitySlip
 * \brief Maxwell velocity-slip model for rarefied wall boundaries.
 *
 * \details
 * The model applies the Maxwell slip relation to the tangential normal
 * derivative of velocity, including optional curvature and thermal-creep
 * corrections. It preserves unconstrained components of the interior
 * velocity gradient.
 */
class dgCompressibleMaxwellVelocitySlip
:
    public dgCompressibleVelocitySlipModel
{
private:

    /// Tangential momentum accommodation coefficient.
    scalar accommodationCoeff_;

    /// Include the thermal-creep contribution.
    Switch thermalCreep_;

    /// Include the curvature correction through the PImc term.
    Switch curvature_;

    /// Reconstruct the velocity gradient from owner-cell conservative DOF0 values.
    tensor cellMeanGradU(const label cellI) const;

public:

    /// Run-time type name.
    TypeName("Maxwell");

    /// Construct from the patch, mesh, thermo model and coefficient dictionary.
    dgCompressibleMaxwellVelocitySlip
    (
        const fvPatch& patch,
        const dgGeomMesh& dgMesh,
        const dgThermoConservative& thermo,
        const dictionary& dict
    );

    /**
     * \brief Calculate the Maxwell curvature stress tensor.
     *
     * \details
     * Returns tauMC = muBC*(gradU.T() - (2/3)*tr(gradU)*I).
     * The wall-normal contraction and tangential projection are applied
     * by the caller.
     *
     * \param muBC Dynamic viscosity at the boundary.
     * \param gradU Velocity-gradient tensor at the boundary.
     * \return Maxwell curvature stress tensor (PImc).
     */
    static tensor calcTauMC(const scalar muBC, const tensor& gradU);

    /**
     * \brief Solve the Maxwell-corrected physical velocity gradient.
     *
     * \param state Boundary state with interior gradients and wall normal.
     * \param Uwall Prescribed wall velocity.
     * \param UMid Physical boundary velocity at the boundary Gauss point.
     * \param gradUBC Corrected full velocity gradient when valid.
     * \return True when the slip length permits a gradient correction.
     */
    virtual bool calcGradU
    (
        const dgCompressibleBoundaryState& state,
        const vector& Uwall,
        const vector& UMid,
        tensor& gradUBC
    ) const override;

    /**
     * \brief Return the Maxwell slip length using the surface temperature.
     * \param state Boundary state used by the existing pressure closure.
     * \return Coefficient multiplying the wall-normal velocity gradient.
     */
    scalar jumpLength(const dgCompressibleBoundaryState& state) const;

    /**
     * \brief Solve the gas velocity at the wall using a finite difference.
     *
     * \details
     * Uses snGradU = normalDeltaCoeff*(USlip - UReference). With centroid
     * data, UReference = Ucentre + gradUMinus & tangentialDelta; otherwise
     * it is reconstructed from the owner-cell conservative means. Slip length,
     * curvature stress and thermal creep use the surface state. Only the
     * tangential velocity slips; the normal velocity follows Uwall.
     *
     * \param state Boundary state with a positive normalDeltaCoeff,
     *     unit normal, surface temperature and gradients.
     * \param Uwall Prescribed wall velocity.
     * \return Gas velocity at the boundary, not velocity relative to the wall.
     */
    virtual vector calcUSlip
    (
        const dgCompressibleBoundaryState& state,
        const vector& Uwall
    ) const override;

    virtual void writeGpuConfig
    (
        dgDeviceCompressibleVelocitySlipConfig& config
    ) const override;
};

} // End namespace Foam

#endif

// ************************************************************************* //
