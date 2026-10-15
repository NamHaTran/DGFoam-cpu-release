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

#ifndef Foam_dgCompressibleIsothermoWallBoundaryField_H
#define Foam_dgCompressibleIsothermoWallBoundaryField_H

#include "dgCompressibleBoundaryField.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
           Class dgCompressibleIsothermoWallBoundaryField Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::dgCompressibleIsothermoWallBoundaryField
 * \brief Isothermal wall with prescribed temperature and velocity.
 *
 * \details
 * This wall model retains the interior density and imposes a
 * conservative boundary state with prescribed temperature and wall velocity:
 *
 * \f[
 *     \mathbf{U}_b = \mathbf{U}_w, \qquad
 *     T_b = T_w, \qquad
 *     \rho_b = \rho^- .
 * \f]
 *
 * Boundary momentum and energy are reconstructed from this density and the
 * prescribed wall values. Density reconstruction from owner-cell mean
 * pressure is retained as commented backup in the implementation.
 *
 * The ghost state keeps interior density and temperature and reflects
 * interior velocity about the prescribed wall velocity. The physical
 * boundary state uses \f$T_w\f$ and \f$\mathbf{U}_w\f$.
 *
 * Required/optional dictionary entries:
 * \verbatim
 * TValue                    300;       // Required fixed wall temperature
 * Uwall                     (0 0 0);   // Optional prescribed wall velocity
 * \endverbatim
 */
class dgCompressibleIsothermoWallBoundaryField
:
    public dgCompressibleBoundaryField
{
private:

    /** \brief Prescribed wall temperature. */
    scalar TWall_;

    /** \brief Prescribed wall velocity. */
    vector UWall_;

public:

    TypeName("compressible::isothermoWall");

    /**
     * \brief Construct from patch, DG mesh, thermodynamics, and dictionary.
     *
     * \details
     * Reads the prescribed wall temperature and velocity.
     */
    dgCompressibleIsothermoWallBoundaryField
    (
        const fvPatch& patch,
        const dgGeomMesh& dgMesh,
        const dgThermoConservative& thermo,
        const dictionary& dict
    );

    /** \brief Default destructor. */
    virtual ~dgCompressibleIsothermoWallBoundaryField() = default;

    /**
     * \brief Build the conservative ghost and physical boundary states.
     *
     * \details
     * Uses interior density and prescribed wall temperature for the boundary
     * state, then reflects velocity about the wall velocity for the ghost.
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

    /** \brief Reflect the normal density derivative at the ghost trace. */
    virtual void evaluateGradientGhost
    (
        const BoundaryPoint& point,
        const GradientInput<tensor>& minus,
        GradientOutput<tensor>& plus
    ) const override;

    /** \brief Reflect the normal density derivative at the ghost trace. */
    virtual void evaluateGradientGhost
    (
        const BoundaryPoint& point,
        const GradientInput<symmTensor>& minus,
        GradientOutput<symmTensor>& plus
    ) const override;

    /** \brief Reflect the normal density derivative at the ghost trace. */
    virtual void evaluateGradientGhost
    (
        const BoundaryPoint& point,
        const GradientInput<sphericalTensor>& minus,
        GradientOutput<sphericalTensor>& plus
    ) const override;

    /** \brief Remove the normal density derivative at the wall trace. */
    virtual void evaluateGradientMid
    (
        const BoundaryPoint& point,
        const GradientInput<tensor>& minus,
        GradientOutput<tensor>& mid
    ) const override;

    /** \brief Remove the normal density derivative at the wall trace. */
    virtual void evaluateGradientMid
    (
        const BoundaryPoint& point,
        const GradientInput<symmTensor>& minus,
        GradientOutput<symmTensor>& mid
    ) const override;

    /** \brief Remove the normal density derivative at the wall trace. */
    virtual void evaluateGradientMid
    (
        const BoundaryPoint& point,
        const GradientInput<sphericalTensor>& minus,
        GradientOutput<sphericalTensor>& mid
    ) const override;

    /** \brief Check that the boundary condition is applied on a wall patch. */
    virtual void checkPatchType() const override;
};

} // End namespace Foam

#endif

// ************************************************************************* //
