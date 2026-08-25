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

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgCompressibleAdiabaticWallBoundaryField_H
#define Foam_dgCompressibleAdiabaticWallBoundaryField_H

#include "dgCompressibleBoundaryField.H"
#include "dgCompressibleBoundaryState.H"
// Temporarily disabled while the adiabatic no-slip wall is simplified.
// #include "autoPtr.H"
// #include "gpuDgCompressibleVelocitySlipConfig.H"

namespace Foam
{

// class dgCompressibleVelocitySlipModel;

/*---------------------------------------------------------------------------*\
           Class dgCompressibleAdiabaticWallBoundaryField Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::dgCompressibleAdiabaticWallBoundaryField
 * \brief Adiabatic wall condition for compressible DG fields.
 *
 * \details
 * Reconstructs the owner-side primitive state at each boundary Gauss point and
 * imposes an adiabatic wall.  The thermal condition is strictly zero heat
 * flux: the boundary temperature is the reconstructed owner temperature and no
 * temperature-jump model is applied by this boundary condition.
 *
 * \f[
 *     \mathbf{U}_b = \mathbf{U}_w, \qquad
 *     T^+ = T^-, \qquad
 *     p^+ = p^- .
 * \f]
 *
 * The wall velocity defaults to zero.  When \c enableUSlip is true, the
 * selected \c USlipModel computes the tangential wall state.  Since the wall
 * remains adiabatic, the reusable boundary state passes \c gradTMinus as zero
 * to velocity-slip models, disabling thermal-creep contributions that depend
 * on the temperature gradient.
 *
 * Required/optional dictionary entries:
 * \verbatim
 * weakEnforcement                    false;  // Optional weak ghost velocity near tangential flow
 * weakEnforcementTangentialAngleTolDeg 5;    // Optional angular tolerance around 90 deg
 * weakEnforcementTangentialMinSpeed  1e-6;   // Optional minimum speed for angle test
 * enableUSlip                        false;  // Optional Maxwell-type slip correction
 * USlipModel                         Maxwell;// Required only when enableUSlip is true
 * USlipCoefficients                  { ... } // Optional model-specific coefficients
 * Uwall                              (0 0 0);// Optional prescribed wall velocity
 * \endverbatim
 *
 * The ghost conservative state is recovered from
 * \f$(p^-, T^-, \mathbf{U}_b)\f$ via the active thermodynamic model, where
 * \f$\mathbf{U}_b\f$ is either \c Uwall or the slip-model velocity.
 */
class dgCompressibleAdiabaticWallBoundaryField
:
    public dgCompressibleBoundaryField
{
private:

#if 0 // Temporarily disabled while USlip support is migrated.
    /** \brief Enable the run-time selectable velocity-slip model. */
    bool enableUSlip_;

    /** \brief Prescribed wall velocity used as no-slip value or slip reference. */
    vector Uwall_;

    /** \brief Optional velocity-slip model, allocated only when enabled. */
    autoPtr<dgCompressibleVelocitySlipModel> USlipModel_;

    /** \brief Packed GPU-side velocity-slip configuration for this patch. */
    dgDeviceCompressibleVelocitySlipConfig gpuUSlipConfig_;

    /** \brief Optional OpenFOAM field name used for GPU-slip post-processing. */
    word USlipFieldName_;

    /**
     * \brief Return the finite-volume normal distance coefficient for a face.
     *
     * \param cellID Owner cell index.
     * \param faceLocalID Local face index in the owner DG cell.
     * \return Patch \c deltaCoeffs value for the corresponding boundary face.
     */
    scalar patchDeltaCoeff
    (
        const label cellID,
        const label faceLocalID
    ) const;
#endif

    /**
     * \brief Gather all quantities required by reusable wall models.
     *
     * \details
     * The state stores conservative owner/ghost values, geometry, and the
     * owner-side velocity gradient.  For this adiabatic condition
     * \c gradTMinus is deliberately set to zero before passing the state to a
     * velocity-slip model.
     */
    dgCompressibleBoundaryState makeBoundaryState
    (
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const scalar rhoMinus,
        const vector& rhoUMinus,
        const scalar EMinus,
        const scalar rhoPlus = Zero,
        const vector& rhoUPlus = vector::zero,
        const scalar EPlus = Zero
    ) const;

    /**
     * \brief Compute the boundary velocity for the current Gauss point.
     *
     * \details
     * Returns \c Uwall_ when slip is disabled, otherwise delegates to
     * \c USlipModel_ using the preassembled boundary state.
     */
    vector wallVelocity
    (
        const dgCompressibleBoundaryState& state,
        const vector& UMinus
    ) const;

public:

    TypeName("compressible::adiabaticWall");

    inline label boundaryConditionId() const override
    {
        return boundaryConditionIds::toLabel
        (
            boundaryConditionIds::compressibleBoundaryCondition::
                dgCompressibleAdiabaticWallBoundaryField
        );
    }

    /**
     * \brief Construct from patch, DG mesh, thermodynamics, and dictionary.
     *
     * \details
     * Reads \c weakEnforcement, \c enableUSlip, optional \c Uwall, and
     * constructs the selected velocity-slip model when requested.
     * Temperature-jump entries are ignored by design for an adiabatic wall.
     */
    dgCompressibleAdiabaticWallBoundaryField
    (
        const fvPatch& patch,
        const dgGeomMesh& dgMesh,
        const dgThermoConservative& thermo,
        const dictionary& dict
    );

    /** \brief Default destructor. */
    virtual ~dgCompressibleAdiabaticWallBoundaryField() = default;

    /**
     * \brief Build the conservative ghost state for the adiabatic wall.
     *
     * \details
     * Reconstructs \f$T^-\f$ and \f$p^-\f$ from the owner conservative state,
     * evaluates the wall/slip velocity, keeps \f$T^+=T^-\f$, applies the
     * selected velocity enforcement, and converts the resulting primitive
     * ghost state to conservative variables.
     *
     * \param cellID Owner cell index.
     * \param faceLocalID Local face index on the owner cell.
     * \param localGauss Local Gauss-point index on the face.
     * \param n Outward unit normal of the owner cell.
     * \param rhoMinus Interior density.
     * \param rhoUMinus Interior momentum.
     * \param EMinus Interior total energy.
     * \param rhoPlus Ghost density.
     * \param rhoUPlus Ghost momentum.
     * \param EPlus Ghost total energy.
     */
    virtual void updateConservativeGhostState
    (
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const scalar rhoMinus,
        const vector& rhoUMinus,
        const scalar EMinus,
        scalar& rhoPlus,
        vector& rhoUPlus,
        scalar& EPlus
    ) const override;

    /**
     * \brief Build the conservative value used as the primitive boundary state.
     *
     * \details
     * Stores the target boundary state directly, without the mirrored ghost
     * velocity used for strong enforcement.
     */
    virtual void updateConservativeBCValue
    (
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const scalar rhoMinus,
        const vector& rhoUMinus,
        const scalar EMinus,
        scalar& rhoBC,
        vector& rhoUBC,
        scalar& EBC
    ) const override;

    virtual void updatePrimitiveGradientGhostState
    (
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const vector& gradRhoMinus,
        const tensor& gradUMinus,
        const vector& gradTMinus,
        const vector& gradPMinus,
        vector& gradRhoPlus,
        tensor& gradUPlus,
        vector& gradTPlus,
        vector& gradPPlus
    ) const override;

    virtual void updatePrimitiveGradientGhostState
    (
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const vector& gradRhoMinus,
        const symmTensor& gradUMinus,
        const vector& gradTMinus,
        const vector& gradPMinus,
        vector& gradRhoPlus,
        symmTensor& gradUPlus,
        vector& gradTPlus,
        vector& gradPPlus
    ) const override;

    virtual void updatePrimitiveGradientGhostState
    (
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const vector& gradRhoMinus,
        const sphericalTensor& gradUMinus,
        const vector& gradTMinus,
        const vector& gradPMinus,
        vector& gradRhoPlus,
        sphericalTensor& gradUPlus,
        vector& gradTPlus,
        vector& gradPPlus
    ) const override;

    virtual void updatePrimitiveGradientBCValue
    (
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const vector& gradRhoMinus,
        const tensor& gradUMinus,
        const vector& gradTMinus,
        const vector& gradPMinus,
        vector& gradRhoBC,
        tensor& gradUBC,
        vector& gradTBC,
        vector& gradPBC
    ) const override;

    virtual void updatePrimitiveGradientBCValue
    (
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const vector& gradRhoMinus,
        const symmTensor& gradUMinus,
        const vector& gradTMinus,
        const vector& gradPMinus,
        vector& gradRhoBC,
        symmTensor& gradUBC,
        vector& gradTBC,
        vector& gradPBC
    ) const override;

    virtual void updatePrimitiveGradientBCValue
    (
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const vector& gradRhoMinus,
        const sphericalTensor& gradUMinus,
        const vector& gradTMinus,
        const vector& gradPMinus,
        vector& gradRhoBC,
        sphericalTensor& gradUBC,
        vector& gradTBC,
        vector& gradPBC
    ) const override;

    /** \brief Check that the boundary condition is applied on a wall patch. */
    virtual void checkPatchType() const override;

#if 0 // Temporarily disabled while USlip support is migrated.
    bool enableUSlip() const
    {
        return enableUSlip_;
    }

    const dgDeviceCompressibleVelocitySlipConfig& gpuUSlipConfig() const
    {
        return gpuUSlipConfig_;
    }

    const word& USlipOutputFieldName() const
    {
        return USlipFieldName_;
    }
#endif
};

} // End namespace Foam

#endif

// ************************************************************************* //
