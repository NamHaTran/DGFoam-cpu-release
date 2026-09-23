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
 * This wall model reconstructs the interior face pressure and imposes a
 * conservative boundary state with prescribed temperature and wall velocity:
 *
 * \f[
 *     \mathbf{U}_b = \mathbf{U}_w, \qquad
 *     T_b = T_w, \qquad
 *     p_b = p^- .
 * \f]
 *
 * The face pressure is recovered from its conservative state via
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
     * Uses face pressure and prescribed wall temperature for the boundary
     * state, then reflects velocity about the wall velocity for the ghost.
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
     * \param rhoBC Physical boundary density.
     * \param rhoUBC Physical boundary momentum.
     * \param EBC Physical boundary total energy.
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

    /** \brief Reflect the normal density derivative at the ghost trace. */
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

    /** \brief Reflect the normal density derivative at the ghost trace. */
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

    /** \brief Reflect the normal density derivative at the ghost trace. */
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

    /** \brief Remove the normal density derivative at the wall trace. */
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

    /** \brief Remove the normal density derivative at the wall trace. */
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

    /** \brief Remove the normal density derivative at the wall trace. */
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
};

} // End namespace Foam

#endif

// ************************************************************************* //
