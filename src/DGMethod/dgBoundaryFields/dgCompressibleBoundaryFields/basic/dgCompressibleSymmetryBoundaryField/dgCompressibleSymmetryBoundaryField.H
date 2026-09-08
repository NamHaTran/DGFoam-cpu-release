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
    Foam::dgCompressibleSymmetryBoundaryField

Description
    Symmetry boundary states and gradients for compressible DG fields.

SourceFiles
    dgCompressibleSymmetryBoundaryField.C
    compressibleSymmetryUpdateConservativeFieldStatesI.H
    compressibleSymmetryUpdateAdditionalFieldStatesI.H
    compressibleSymmetryUpdatePrimitiveFieldStatesI.H

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgCompressibleSymmetryBoundaryField_H
#define Foam_dgCompressibleSymmetryBoundaryField_H

#include "dgCompressibleBoundaryField.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
             Class dgCompressibleSymmetryBoundaryField Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::dgCompressibleSymmetryBoundaryField
 * \brief Symmetry boundary condition for compressible DG states.
 *
 * \details
 * This boundary condition reflects only the normal component of momentum and
 * leaves density and total energy unchanged:
 *
 * \f[
 *     \rho^+ = \rho^-,
 *     \qquad
 *     E^+ = E^-,
 * \f]
 *
 * \f[
 *     \rho\mathbf{U}^+
 *     =
 *     \rho\mathbf{U}^-
 *     -
 *     2\left(\mathbf{n}\cdot\rho\mathbf{U}^-\right)\mathbf{n}.
 * \f]
 *
 * Equivalently, in primitive variables the tangential velocity is preserved
 * and the normal velocity changes sign across the symmetry plane.
 * The supplied normal must be a unit vector. Physical conservative boundary
 * values retain density and total energy and remove normal momentum.
 *
 * Additional scalar fields are copied, vectors are reflected, and tensors
 * use the two-sided reflection \f$R A R\f$, where
 * \f$R = I - 2\mathbf{n}\mathbf{n}^{T}\f$. Their middle values are
 * arithmetic averages of the interior and ghost states.
 *
 * Scalar gradients are reflected as vectors. Velocity gradients use
 * two-sided tensor reflection; spherical tensors remain unchanged.
 * Physical gradient values use the tangential projection
 * \f$P = I - \mathbf{n}\mathbf{n}^{T}\f$, applied on both sides for
 * tensor gradients. These projected values are computed separately from
 * the additional-field middle values.
 *
 * The boundary condition requires a patch of type \c symmetry and has no
 * condition-specific GPU parameters.
 */
class dgCompressibleSymmetryBoundaryField
:
    public dgCompressibleBoundaryField
{
private:

public:

    //- Runtime type information
    TypeName("compressible::symmetry");

    /**
     * \brief Return the identifier used for boundary-condition dispatch.
     */
    inline label boundaryConditionId() const override
    {
        return boundaryConditionIds::toLabel
        (
            boundaryConditionIds::compressibleBoundaryCondition::
                dgCompressibleSymmetryBoundaryField
        );
    }

    // Constructors

    /**
     * \brief Construct from the patch, DG mesh, thermodynamics, and dictionary.
     *
     * \param[in] patch Boundary patch.
     * \param[in] dgMesh DG geometric mesh.
     * \param[in] thermo Conservative thermodynamics model.
     * \param[in] dict Boundary-condition dictionary.
     */
    dgCompressibleSymmetryBoundaryField
    (
        const fvPatch& patch,
        const dgGeomMesh& dgMesh,
        const dgThermoConservative& thermo,
        const dictionary& dict
    );

    /** \brief Default destructor. */
    virtual ~dgCompressibleSymmetryBoundaryField() = default;

    /**
     * \brief Reflect normal momentum to construct the conservative ghost state.
     *
     * Density and total energy per unit volume are copied from the interior.
     *
     * \param[in] cellID Owner cell index (unused).
     * \param[in] faceLocalID Local face index on the owner cell (unused).
     * \param[in] localGauss Face Gauss-point index (unused).
     * \param[in] n Outward unit normal of the owner cell.
     * \param[in] rhoMinus Interior density.
     * \param[in] rhoUMinus Interior momentum per unit volume.
     * \param[in] EMinus Interior total energy per unit volume.
     * \param[out] rhoPlus Ghost density.
     * \param[out] rhoUPlus Reflected ghost momentum.
     * \param[out] EPlus Ghost total energy per unit volume.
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
     * \brief Set physical boundary values with tangential momentum.
     *
     * Density and total energy per unit volume are copied from the interior.
     *
     * \param[in] cellID Owner cell index (unused).
     * \param[in] faceLocalID Local face index on the owner cell (unused).
     * \param[in] localGauss Face Gauss-point index (unused).
     * \param[in] n Outward unit normal of the owner cell.
     * \param[in] rhoMinus Interior density.
     * \param[in] rhoUMinus Interior momentum per unit volume.
     * \param[in] EMinus Interior total energy per unit volume.
     * \param[out] rhoBC Boundary density.
     * \param[out] rhoUBC Tangential boundary momentum.
     * \param[out] EBC Boundary total energy per unit volume.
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

    /**
     * \brief Set additional scalar ghost and middle states.
     *
     * Copies the interior scalar to both output states.
     *
     * \param[in] fieldName Additional field name (unused).
     * \param[in] cellID Owner cell index (unused).
     * \param[in] faceLocalID Local face index on the owner cell (unused).
     * \param[in] localGauss Face Gauss-point index (unused).
     * \param[in] n Outward unit normal of the owner cell.
     * \param[in] minus Interior field value.
     * \param[out] plus Ghost field value.
     * \param[out] mid Arithmetic mean of the interior and ghost values.
     */
    virtual void updateAdditionalFieldGhostState
    (
        const word& fieldName,
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const scalar& minus,
        scalar& plus,
        scalar& mid
    ) const override;

    /**
     * \brief Set additional vector ghost and middle states.
     *
     * Reflects the normal component; the middle state is tangential.
     *
     * \param[in] fieldName Additional field name (unused).
     * \param[in] cellID Owner cell index (unused).
     * \param[in] faceLocalID Local face index on the owner cell (unused).
     * \param[in] localGauss Face Gauss-point index (unused).
     * \param[in] n Outward unit normal of the owner cell.
     * \param[in] minus Interior field value.
     * \param[out] plus Ghost field value.
     * \param[out] mid Arithmetic mean of the interior and ghost values.
     */
    virtual void updateAdditionalFieldGhostState
    (
        const word& fieldName,
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const vector& minus,
        vector& plus,
        vector& mid
    ) const override;

    /**
     * \brief Set additional tensor ghost and middle states.
     *
     * Applies two-sided reflection; the middle state is the arithmetic
     * mean of interior and ghost tensors.
     *
     * \param[in] fieldName Additional field name (unused).
     * \param[in] cellID Owner cell index (unused).
     * \param[in] faceLocalID Local face index on the owner cell (unused).
     * \param[in] localGauss Face Gauss-point index (unused).
     * \param[in] n Outward unit normal of the owner cell.
     * \param[in] minus Interior field value.
     * \param[out] plus Ghost field value.
     * \param[out] mid Arithmetic mean of the interior and ghost values.
     */
    virtual void updateAdditionalFieldGhostState
    (
        const word& fieldName,
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const tensor& minus,
        tensor& plus,
        tensor& mid
    ) const override;

    /**
     * \brief Reflect the additional vector gradient across the boundary.
     *
     * \param[in] n Outward unit normal of the owner cell.
     * \param[in] minus Interior gradient.
     * \param[out] plus Ghost gradient.
     */
    virtual void updateAdditionalGradientGhostState
    (
        const vector& n,
        const vector& minus,
        vector& plus
    ) const override;

    /**
     * \brief Reflect the additional tensor gradient across the boundary.
     *
     * Applies the reflection on both tensor indices.
     *
     * \param[in] n Outward unit normal of the owner cell.
     * \param[in] minus Interior gradient.
     * \param[out] plus Ghost gradient.
     */
    virtual void updateAdditionalGradientGhostState
    (
        const vector& n,
        const tensor& minus,
        tensor& plus
    ) const override;

    /**
     * \brief Project the additional vector gradient onto the boundary.
     *
     * \param[in] n Outward unit normal of the owner cell.
     * \param[in] minus Interior gradient.
     * \param[out] BCValue Physical boundary gradient.
     */
    virtual void updateAdditionalGradientBCValue
    (
        const vector& n,
        const vector& minus,
        vector& BCValue
    ) const override;

    /**
     * \brief Project the additional tensor gradient onto the boundary.
     *
     * Applies the tangential projection on both tensor indices.
     *
     * \param[in] n Outward unit normal of the owner cell.
     * \param[in] minus Interior gradient.
     * \param[out] BCValue Physical boundary gradient.
     */
    virtual void updateAdditionalGradientBCValue
    (
        const vector& n,
        const tensor& minus,
        tensor& BCValue
    ) const override;

    /**
     * \brief Reflect primitive gradients with a full-tensor velocity gradient.
     *
     * Scalar gradients are reflected as vectors; the velocity gradient
     * uses reflection on both tensor indices.
     *
     * \param[in] cellID Owner cell index (unused).
     * \param[in] faceLocalID Local face index on the owner cell (unused).
     * \param[in] localGauss Face Gauss-point index (unused).
     * \param[in] n Outward unit normal of the owner cell.
     * \param[in] gradRhoMinus Interior density gradient.
     * \param[in] gradUMinus Interior velocity gradient.
     * \param[in] gradTMinus Interior temperature gradient.
     * \param[in] gradPMinus Interior pressure gradient.
     * \param[out] gradRhoPlus Ghost density gradient.
     * \param[out] gradUPlus Ghost velocity gradient.
     * \param[out] gradTPlus Ghost temperature gradient.
     * \param[out] gradPPlus Ghost pressure gradient.
     */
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

    /**
     * \brief Reflect primitive gradients with a symmetric-tensor velocity gradient.
     *
     * Scalar gradients are reflected as vectors; the velocity gradient
     * uses reflection on both tensor indices.
     *
     * \param[in] cellID Owner cell index (unused).
     * \param[in] faceLocalID Local face index on the owner cell (unused).
     * \param[in] localGauss Face Gauss-point index (unused).
     * \param[in] n Outward unit normal of the owner cell.
     * \param[in] gradRhoMinus Interior density gradient.
     * \param[in] gradUMinus Interior velocity gradient.
     * \param[in] gradTMinus Interior temperature gradient.
     * \param[in] gradPMinus Interior pressure gradient.
     * \param[out] gradRhoPlus Ghost density gradient.
     * \param[out] gradUPlus Ghost velocity gradient.
     * \param[out] gradTPlus Ghost temperature gradient.
     * \param[out] gradPPlus Ghost pressure gradient.
     */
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

    /**
     * \brief Reflect primitive gradients with a spherical-tensor velocity gradient.
     *
     * Scalar gradients are reflected as vectors. The spherical velocity
     * gradient is invariant under the two-sided reflection.
     *
     * \param[in] cellID Owner cell index (unused).
     * \param[in] faceLocalID Local face index on the owner cell (unused).
     * \param[in] localGauss Face Gauss-point index (unused).
     * \param[in] n Outward unit normal of the owner cell.
     * \param[in] gradRhoMinus Interior density gradient.
     * \param[in] gradUMinus Interior velocity gradient.
     * \param[in] gradTMinus Interior temperature gradient.
     * \param[in] gradPMinus Interior pressure gradient.
     * \param[out] gradRhoPlus Ghost density gradient.
     * \param[out] gradUPlus Ghost velocity gradient.
     * \param[out] gradTPlus Ghost temperature gradient.
     * \param[out] gradPPlus Ghost pressure gradient.
     */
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

    /**
     * \brief Project primitive gradients with a full-tensor velocity gradient.
     *
     * Scalar gradients use tangential projection; the velocity gradient
     * uses projection on both tensor indices.
     *
     * \param[in] cellID Owner cell index (unused).
     * \param[in] faceLocalID Local face index on the owner cell (unused).
     * \param[in] localGauss Face Gauss-point index (unused).
     * \param[in] n Outward unit normal of the owner cell.
     * \param[in] gradRhoMinus Interior density gradient.
     * \param[in] gradUMinus Interior velocity gradient.
     * \param[in] gradTMinus Interior temperature gradient.
     * \param[in] gradPMinus Interior pressure gradient.
     * \param[out] gradRhoBC Physical boundary density gradient.
     * \param[out] gradUBC Physical boundary velocity gradient.
     * \param[out] gradTBC Physical boundary temperature gradient.
     * \param[out] gradPBC Physical boundary pressure gradient.
     */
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

    /**
     * \brief Project primitive gradients with a symmetric-tensor velocity gradient.
     *
     * Scalar gradients use tangential projection; the velocity gradient
     * uses projection on both tensor indices.
     *
     * \param[in] cellID Owner cell index (unused).
     * \param[in] faceLocalID Local face index on the owner cell (unused).
     * \param[in] localGauss Face Gauss-point index (unused).
     * \param[in] n Outward unit normal of the owner cell.
     * \param[in] gradRhoMinus Interior density gradient.
     * \param[in] gradUMinus Interior velocity gradient.
     * \param[in] gradTMinus Interior temperature gradient.
     * \param[in] gradPMinus Interior pressure gradient.
     * \param[out] gradRhoBC Physical boundary density gradient.
     * \param[out] gradUBC Physical boundary velocity gradient.
     * \param[out] gradTBC Physical boundary temperature gradient.
     * \param[out] gradPBC Physical boundary pressure gradient.
     */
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

    /**
     * \brief Require a patch of type symmetry.
     *
     * Reports a fatal error if the patch type is incompatible.
     */
    virtual void checkPatchType() const override;
};

} // End namespace Foam

#endif

// ************************************************************************* //
