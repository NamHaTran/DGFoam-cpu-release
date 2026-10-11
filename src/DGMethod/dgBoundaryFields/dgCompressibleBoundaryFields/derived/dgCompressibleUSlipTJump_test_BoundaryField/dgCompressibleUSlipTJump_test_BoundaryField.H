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
    Foam::dgCompressibleUSlipTJump_test_BoundaryField

Description
    Velocity-slip and temperature-jump test boundary, cloned from USlipTJump.

SourceFiles
    dgCompressibleUSlipTJump_test_BoundaryField.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgCompressibleUSlipTJump_test_BoundaryField_H
#define Foam_dgCompressibleUSlipTJump_test_BoundaryField_H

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
           Class dgCompressibleUSlipTJump_test_BoundaryField Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::dgCompressibleUSlipTJump_test_BoundaryField
 * \brief Velocity-slip and temperature-jump wall for compressible DG fields.
 *
 * \details
 * The selected Smoluchowski and Maxwell models compute physical wall
 * temperature and velocity. Ghost primitives reflect the interior values
 * about these wall values, retaining interior density. Ghost and middle
 * conservative states are reconstructed from their respective primitives.
 * The models also correct the physical temperature and velocity gradients.
 *
 * Required/optional dictionary entries:
 * \verbatim
 * TValue                    300;       // Required fixed wall temperature
 * UField                    U;         // Optional velocity field name
 * TField                    T;         // Optional temperature field name
 * USlipModel                Maxwell;   // Required velocity-slip model
 * USlipCoefficients         { ... }    // Optional model coefficients
 * TJumpModel                Smoluchowski; // Required temperature-jump model
 * TJumpCoefficients         { ... }    // Optional model coefficients
 * Uwall                     (0 0 0);   // Optional prescribed wall velocity
 * \endverbatim
 */
class dgCompressibleUSlipTJump_test_BoundaryField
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

    /** \brief Prescribed wall velocity used as no-slip/slip reference. */
    vector UWall_;

    /** \brief Selected velocity-slip model. */
    autoPtr<dgCompressibleVelocitySlipModel> USlipModel_;

    /** \brief Selected temperature-jump model. */
    autoPtr<dgCompressibleTemperatureJumpModel> TJumpModel_;

    /** \brief Packed GPU-side velocity-slip configuration for this patch. */
    dgDeviceCompressibleVelocitySlipConfig gpuUSlipConfig_;

    /** \brief Packed GPU-side temperature-jump configuration for this patch. */
    dgDeviceCompressibleTemperatureJumpConfig gpuTJumpConfig_;

    /** \brief Set centroid state and geometry at the selected face Gauss point. */
    void setCellCentreState(dgCompressibleBoundaryState& state) const;

    /**
     * \brief Correct the physical velocity and temperature gradients.
     *
     * \details
     * Uses the selected slip and jump models to replace the constrained
     * wall-normal derivatives while retaining the unconstrained components.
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

public:

    TypeName("compressible::USlipTJump_test");

    /**
     * \brief Construct from patch, DG mesh, thermodynamics, and dictionary.
     *
     * \details
     * Reads fixed wall values and constructs the slip/jump models.
     */
    dgCompressibleUSlipTJump_test_BoundaryField
    (
        const fvPatch& patch,
        const dgGeomMesh& dgMesh,
        const dgThermoConservative& thermo,
        const dictionary& dict
    );

    /** \brief Default destructor. */
    virtual ~dgCompressibleUSlipTJump_test_BoundaryField() = default;

    /**
     * \brief Reflect ghost momentum and rebuild the slip/jump wall state.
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
     * \param rhoBC Physical middle density.
     * \param rhoUBC Physical middle momentum.
     * \param EBC Physical middle total energy.
     */
    virtual void updateConservativeFieldStates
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
        scalar& EPlus,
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
