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
 * This boundary condition reflects only the normal component of momentum by
 * default and leaves density and total energy unchanged:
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
 * use the two-sided reflection \f$R A R\f$ by default, where
 * \f$R = I - 2\mathbf{n}\mathbf{n}^{T}\f$. Their middle values retain
 * the values defined by full reflection when weak enforcement is active.
 *
 * Scalar gradients are reflected as vectors. Velocity gradients use
 * two-sided tensor reflection; spherical tensors remain unchanged.
 * Physical gradient values use the tangential projection
 * \f$P = I - \mathbf{n}\mathbf{n}^{T}\f$, applied on both sides for
 * tensor gradients. These projected values are computed separately from
 * the additional-field middle values.
 *
 * The boundary condition requires a patch of type \c symmetry. Optional
 * \c weakEnforce (default \c false) projects ghost vectors and tensors when
 * the interior momentum is within \c anglTolDeg degrees of tangential flow.
 * The angle tolerance is required when \c weakEnforce is true. Physical
 * boundary values and scalar fields are unaffected.
 */
class dgCompressibleSymmetryBoundaryField
:
    public dgCompressibleBoundaryField
{
private:

    /** \brief Enable tangential projection of selected ghost states. */
    bool weakEnforce_;

    /** \brief Angular tolerance about 90 degrees, in degrees. */
    scalar anglTolDeg_;

    /** \brief Test the interior momentum direction against the face normal. */
    bool useWeakGhostState(const vector& n, const vector& rhoUMinus) const;

    /** \brief Read interior momentum at a face Gauss point. */
    const vector& interiorMomentum
    (
        const label cellID,
        const label faceLocalID,
        const label localGauss
    ) const;

public:

    //- Runtime type information
    TypeName("compressible::symmetry");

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
     * \brief Update the conservative ghost and physical boundary states.
     *
     * \details
     * Reflects ghost momentum, or projects it when weak enforcement applies.
     * The physical boundary momentum is always tangential.
     *
     * \param point Boundary addressing and outward unit normal.
     * \param minus Interior values read at the current evaluation step.
     * \param states Independent conservative ghost and physical outputs.
     */
    virtual void evaluateState
    (
        const BoundaryPoint& point,
        const ConservativeState& minus,
        BoundaryStates& states
    ) const override;

    /**
     * \brief Set additional scalar ghost and middle states.
     *
     * Copies the interior scalar to both output states.
     *
     * \param point Boundary addressing and outward unit normal.
     * \param fieldName Name of the additional conservative field.
     * \param minus Interior values read at the current evaluation step.
     * \param traces Writable independent ghost and physical trace references.
     */
    virtual void evaluateAdditional
    (
        const BoundaryPoint& point,
        const word& fieldName,
        const scalar& minus,
        TracePair<scalar> traces
    ) const override;

    /**
     * \brief Set additional vector ghost and middle states.
     *
     * Reflects or removes the normal component; the middle state is tangential.
     *
     * \param point Boundary addressing and outward unit normal.
     * \param fieldName Name of the additional conservative field.
     * \param minus Interior values read at the current evaluation step.
     * \param traces Writable independent ghost and physical trace references.
     */
    virtual void evaluateAdditional
    (
        const BoundaryPoint& point,
        const word& fieldName,
        const vector& minus,
        TracePair<vector> traces
    ) const override;

    /**
     * \brief Set additional tensor ghost and middle states.
     *
     * Applies two-sided reflection or tangential projection. The middle
     * state retains the mean of the interior and fully reflected tensors.
     *
     * \param point Boundary addressing and outward unit normal.
     * \param fieldName Name of the additional conservative field.
     * \param minus Interior values read at the current evaluation step.
     * \param traces Writable independent ghost and physical trace references.
     */
    virtual void evaluateAdditional
    (
        const BoundaryPoint& point,
        const word& fieldName,
        const tensor& minus,
        TracePair<tensor> traces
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
     * \brief Set primitive ghost gradients with a full-tensor velocity gradient.
     *
     * Scalar gradients are reflected as vectors; the velocity gradient
     * uses reflection or projection on both tensor indices.
     *
     * \param point Boundary addressing and outward unit normal.
     * \param minus Interior values read at the current evaluation step.
     * \param plus Writable ghost primitive-gradient references.
     */
    virtual void evaluateGradientGhost
    (
        const BoundaryPoint& point,
        const GradientInput<tensor>& minus,
        GradientOutput<tensor>& plus
    ) const override;

    /**
     * \brief Set primitive ghost gradients with a symmetric velocity gradient.
     *
     * Scalar gradients are reflected as vectors; the velocity gradient
     * uses reflection or projection on both tensor indices.
     *
     * \param point Boundary addressing and outward unit normal.
     * \param minus Interior values read at the current evaluation step.
     * \param plus Writable ghost primitive-gradient references.
     */
    virtual void evaluateGradientGhost
    (
        const BoundaryPoint& point,
        const GradientInput<symmTensor>& minus,
        GradientOutput<symmTensor>& plus
    ) const override;

    /**
     * \brief Reflect primitive gradients with a spherical-tensor velocity gradient.
     *
     * Scalar gradients are reflected as vectors. The spherical velocity
     * gradient is invariant under the two-sided reflection.
     *
     * \param point Boundary addressing and outward unit normal.
     * \param minus Interior values read at the current evaluation step.
     * \param plus Writable ghost primitive-gradient references.
     */
    virtual void evaluateGradientGhost
    (
        const BoundaryPoint& point,
        const GradientInput<sphericalTensor>& minus,
        GradientOutput<sphericalTensor>& plus
    ) const override;

    /**
     * \brief Project primitive gradients with a full-tensor velocity gradient.
     *
     * Scalar gradients use tangential projection; the velocity gradient
     * uses projection on both tensor indices.
     *
     * \param point Boundary addressing and outward unit normal.
     * \param minus Interior values read at the current evaluation step.
     * \param mid Writable physical primitive-gradient references.
     */
    virtual void evaluateGradientMid
    (
        const BoundaryPoint& point,
        const GradientInput<tensor>& minus,
        GradientOutput<tensor>& mid
    ) const override;

    /**
     * \brief Project primitive gradients with a symmetric-tensor velocity gradient.
     *
     * Scalar gradients use tangential projection; the velocity gradient
     * uses projection on both tensor indices.
     *
     * \param point Boundary addressing and outward unit normal.
     * \param minus Interior values read at the current evaluation step.
     * \param mid Writable physical primitive-gradient references.
     */
    virtual void evaluateGradientMid
    (
        const BoundaryPoint& point,
        const GradientInput<symmTensor>& minus,
        GradientOutput<symmTensor>& mid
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
