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

#ifndef Foam_dgCompressibleUSlipTJumpBoundaryField_H
#define Foam_dgCompressibleUSlipTJumpBoundaryField_H

#include "autoPtr.H"
#include "dgCompressibleBoundaryField.H"
#include "dgCompressibleBoundaryState.H"
#include "dgField.H"
#include "gpuDgCompressibleTemperatureJumpConfig.H"
#include "gpuDgCompressibleVelocitySlipConfig.H"

namespace Foam
{

class dgCompressibleTemperatureJumpModel;
class dgCompressibleVelocitySlipModel;

/*---------------------------------------------------------------------------*\
           Class dgCompressibleUSlipTJumpBoundaryField Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::dgCompressibleUSlipTJumpBoundaryField
 * \brief Velocity-slip and temperature-jump wall for compressible DG fields.
 *
 * \details
 * This wall model reconstructs the owner-cell mean pressure and imposes a
 * conservative boundary state using wall temperature and velocity:
 *
 * \f[
 *     \mathbf{U}_b = \mathbf{U}_{slip}, \qquad
 *     T_b = T_{jump}, \qquad
 *     p_b = p_{mean} .
 * \f]
 *
 * Optional velocity-slip and temperature-jump models are evaluated during
 * \c prepare() and their results are cached for the current Gauss point.  If a
 * model is disabled, its cached value is set to the prescribed wall value.
 * The conservative state is still applied through a mirrored ghost state.
 *
 * The interior pressure is recovered from the conservative interior state via
 *
 * \f[
 *     \mathbf{U}^- = \frac{\rho\mathbf{U}^-}{\rho^-}, \qquad
 *     k^- = \frac{1}{2}\left|\mathbf{U}^-\right|^2,
 * \f]
 *
 * \f[
 *     h_e^- = \frac{E^-}{\rho^-} - k^-,
 * \qquad
 *     T^- = T(h_e^-),
 * \qquad
 *     p^- = p(\rho^-, T^-).
 * \f]
 *
 * Each ghost conservative component is mirrored about this boundary state:
 * \f$\mathbf{Q}^+ = 2\mathbf{Q}_b - \mathbf{Q}^-\f$.
 *
 * Required/optional dictionary entries:
 * \verbatim
 * TValue                    300;       // Required fixed wall temperature
 * UField                    U;         // Optional velocity field name
 * TField                    T;         // Optional temperature field name
 * enableUSlip               false;     // Optional velocity-slip correction
 * USlipModel                Maxwell;   // Required only when enableUSlip true
 * USlipCoefficients         { ... }    // Optional model coefficients
 * enableTJump               false;     // Optional temperature-jump correction
 * TJumpModel                Smoluchowski;
 * TJumpCoefficients         { ... }    // Optional model coefficients
 * Uwall                     (0 0 0);   // Optional prescribed wall velocity
 * \endverbatim
 */
class dgCompressibleUSlipTJumpBoundaryField
:
    public dgCompressibleBoundaryField
{
private:

    /** \brief Name of the velocity field. */
    word UField_;

    /** \brief Name of the temperature field. */
    word TField_;

    /** \brief Velocity field. */
    const dgField<vector>& U_;

    /** \brief Temperature field. */
    const dgField<scalar>& T_;

    /** \brief Prescribed wall temperature. */
    scalar TWall_;

    /** \brief Enable run-time selectable velocity-slip model. */
    bool enableUSlip_;

    /** \brief Enable run-time selectable temperature-jump model. */
    bool enableTJump_;

    /** \brief Prescribed wall velocity used as no-slip/slip reference. */
    vector UWall_;

    /** \brief Optional velocity-slip model, allocated only when enabled. */
    autoPtr<dgCompressibleVelocitySlipModel> USlipModel_;

    /** \brief Optional temperature-jump model, allocated only when enabled. */
    autoPtr<dgCompressibleTemperatureJumpModel> TJumpModel_;

    /** \brief Packed GPU-side velocity-slip configuration for this patch. */
    dgDeviceCompressibleVelocitySlipConfig gpuUSlipConfig_;

    /** \brief Packed GPU-side temperature-jump configuration for this patch. */
    dgDeviceCompressibleTemperatureJumpConfig gpuTJumpConfig_;

    /** \brief Velocity-slip value prepared for the current Gauss point. */
    mutable vector Uslip_;

    /** \brief Temperature-jump value prepared for the current Gauss point. */
    mutable scalar Tjump_;

    /** \brief Conservative density prepared for the current Gauss point. */
    mutable scalar rhoBC_;

    /** \brief Conservative momentum prepared for the current Gauss point. */
    mutable vector rhoUBC_;

    /** \brief Conservative total energy prepared for the current Gauss point. */
    mutable scalar EBC_;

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

    /**
     * \brief Correct the physical temperature-gradient boundary value.
     *
     * \details
     * Retains the owner-side tangential temperature gradient and replaces its
     * normal component with the gradient obtained from the configured
     * temperature-jump model.
     */
    template<class GradUType>
    inline void updatePrimitiveGradFieldBCValue
    (
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const vector& gradRhoMinus,
        const GradUType& gradUMinus,
        const vector& gradTMinus,
        const vector& gradPMinus,
        vector& gradRhoBC,
        GradUType& gradUBC,
        vector& gradTBC,
        vector& gradPBC
    ) const;

    /**
     * \brief Gather all quantities required by reusable slip/jump models.
     *
     * \details
     * The state includes owner conservative variables, optional ghost
     * placeholders, wall normal, patch distance coefficient, and owner-side
     * velocity/temperature gradients at the same Gauss point.
     *
     * \param TBC Boundary temperature at the face Gauss point.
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
        const scalar TBC,
        const scalar rhoPlus = Zero,
        const vector& rhoUPlus = vector::zero,
        const scalar EPlus = Zero
    ) const;

public:

    TypeName("compressible::USlipTJump");

    inline label boundaryConditionId() const override
    {
        return boundaryConditionIds::toLabel
        (
            boundaryConditionIds::compressibleBoundaryCondition::
                dgCompressibleUSlipTJumpBoundaryField
        );
    }

    /**
     * \brief Construct from patch, DG mesh, thermodynamics, and dictionary.
     *
     * \details
     * Reads fixed wall values and constructs the optional slip/jump models.
     */
    dgCompressibleUSlipTJumpBoundaryField
    (
        const fvPatch& patch,
        const dgGeomMesh& dgMesh,
        const dgThermoConservative& thermo,
        const dictionary& dict
    );

    /** \brief Default destructor. */
    virtual ~dgCompressibleUSlipTJumpBoundaryField() = default;

    /**
     * \brief Prepare slip, jump, and conservative boundary values.
     *
     * \details
     * Evaluates the enabled wall models for the current Gauss point and
     * caches the conservative wall state used by both update methods.
     *
     * \param cellID Owner cell index.
     * \param faceLocalID Local face index on the owner cell.
     * \param localGauss Local Gauss-point index on the face.
     * \param n Outward unit normal of the owner cell.
     * \param rhoMinus Interior density.
     * \param rhoUMinus Interior momentum.
     * \param EMinus Interior total energy.
     */
    virtual void prepare
    (
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const scalar rhoMinus,
        const vector& rhoUMinus,
        const scalar EMinus
    ) const override;

    /**
     * \brief Build the conservative ghost state for the slip/jump wall.
     *
     * \details
     * Mirrors each conservative component about its prepared boundary value.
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
     * Copies the conservative state cached by \c prepare().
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

    /** \brief Correct primitive gradients at the physical wall boundary. */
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

    /** \brief Correct primitive gradients at the physical wall boundary. */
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

    /** \brief Correct primitive gradients at the physical wall boundary. */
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

    /** \brief Return whether the velocity-slip model is enabled. */
    bool enableUSlip() const
    {
        return enableUSlip_;
    }

    /** \brief Return whether the temperature-jump model is enabled. */
    bool enableTJump() const
    {
        return enableTJump_;
    }

    /** \brief Return the packed GPU velocity-slip configuration. */
    const dgDeviceCompressibleVelocitySlipConfig& gpuUSlipConfig() const
    {
        return gpuUSlipConfig_;
    }

    /** \brief Return the packed GPU temperature-jump configuration. */
    const dgDeviceCompressibleTemperatureJumpConfig& gpuTJumpConfig() const
    {
        return gpuTJumpConfig_;
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
