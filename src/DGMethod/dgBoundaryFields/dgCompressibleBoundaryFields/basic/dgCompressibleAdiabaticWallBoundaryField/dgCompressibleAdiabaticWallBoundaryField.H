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

namespace Foam
{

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
 * flux: the boundary temperature is the reconstructed owner temperature.
 *
 * \f[
 *     \mathbf{U}_b = \mathbf{U}_w, \qquad
 *     T^+ = T^-, \qquad
 *     p^+ = p^- .
 * \f]
 *
 * The wall velocity defaults to zero.
 *
 * Required/optional dictionary entries:
 * \verbatim
 * weakEnforcement                    false;  // Optional weak ghost velocity near tangential flow
 * weakEnforcementTangentialAngleTolDeg 5;    // Optional angular tolerance around 90 deg
 * weakEnforcementTangentialMinSpeed  1e-6;   // Optional minimum speed for angle test
 * Uwall                              (0 0 0);// Optional prescribed wall velocity
 * \endverbatim
 *
 * The ghost conservative state is recovered from
 * \f$(p^-, T^-, \mathbf{U}_b)\f$ via the active thermodynamic model, where
 * \f$\mathbf{U}_b\f$ is the prescribed wall velocity.
 */
class dgCompressibleAdiabaticWallBoundaryField
:
    public dgCompressibleBoundaryField
{
public:

    TypeName("compressible::adiabaticWall");

    /**
     * \brief Construct from patch, DG mesh, thermodynamics, and dictionary.
     *
     * \details
     * Creates the adiabatic boundary condition for the selected wall patch.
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
     * \brief Build the conservative ghost and wall boundary states.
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

    virtual void evaluateGradientGhost
    (
        const BoundaryPoint& point,
        const GradientInput<tensor>& minus,
        GradientOutput<tensor>& plus
    ) const override;

    virtual void evaluateGradientGhost
    (
        const BoundaryPoint& point,
        const GradientInput<symmTensor>& minus,
        GradientOutput<symmTensor>& plus
    ) const override;

    virtual void evaluateGradientGhost
    (
        const BoundaryPoint& point,
        const GradientInput<sphericalTensor>& minus,
        GradientOutput<sphericalTensor>& plus
    ) const override;

    virtual void evaluateGradientMid
    (
        const BoundaryPoint& point,
        const GradientInput<tensor>& minus,
        GradientOutput<tensor>& mid
    ) const override;

    virtual void evaluateGradientMid
    (
        const BoundaryPoint& point,
        const GradientInput<symmTensor>& minus,
        GradientOutput<symmTensor>& mid
    ) const override;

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
