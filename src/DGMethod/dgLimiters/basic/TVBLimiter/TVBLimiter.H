/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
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

Class
    Foam::TVBLimiter

Description
    TVB-corrected minmod limiter for DG modal coefficients.

\*---------------------------------------------------------------------------*/

#ifndef Foam_TVBLimiter_H
#define Foam_TVBLimiter_H

#include "dgLimiter.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class TVBLimiter Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::TVBLimiter
 * \brief TVB-minmod modal limiter for scalar and vector DG fields.
 *
 * \details
 * For each selected cell, this limiter compares owner-side face-average jumps
 * with cell-average jumps on both sides of a pair of opposite faces using
 * the TVB-corrected minmod operator
 *
 * \f[
 *     \overline{m}(a_1,\ldots,a_m)
 *     =
 *     \begin{cases}
 *       a_1, & |a_1| \le M h^2, \\
 *       m(a_1,\ldots,a_m), & \text{otherwise}.
 *     \end{cases}
 * \f]
 *
 * For an oriented face, the arguments are the interior face-average jump,
 * the neighbour mean minus the current mean, and the current mean minus the
 * opposite neighbour mean. The TVB length \f$h\f$ is the spacing between
 * those faces. Cells without an available opposite face use two arguments
 * and the existing characteristic cell size.
 *
 * The most restrictive face/component correction is converted to a scalar
 * coefficient \f$\theta \in [0,1]\f$. The cell mean is preserved and all
 * higher-order modal coefficients are scaled by \f$\theta\f$.
 *
 * If a troubled-cell detector is configured, only detected cells are visited.
 * Without a detector, every cell is checked directly by this limiter.
 */
class TVBLimiter
:
    public dgLimiter
{
    // Private data

        /** TVB constant in the relaxation threshold \f$Mh^2\f$. */
        scalar M_;

        /** Include boundary faces by comparing owner and exterior face states. */
        bool includeBoundaryFaces_;

        /** Numerical tolerance used for jump comparison and ratios. */
        scalar tolerance_;

        /** Tracks whether the current cell was modified by limitField(). */
        bool currentCellLimited_;

        /** \brief Validate scalar coefficients read from the dictionary. */
        void validateCoeffs(const dictionary& dict) const;

        /** \brief Limit one scalar DG field and return true when modified. */
        bool limitScalarField
        (
            dgField<scalar>& field,
            const label cellID
        ) const;

        /** \brief Limit one vector DG field and return true when modified. */
        bool limitVectorField
        (
            dgField<vector>& field,
            const label cellID
        ) const;

protected:

        /** \brief Reset per-cell modification state before each correction pass. */
        virtual void preCorrect() override;

        /** \brief Apply TVB limiting to one scalar field in one cell. */
        virtual void limitField
        (
            dgField<scalar>& field,
            const label cellID
        ) override;

        /** \brief Apply TVB limiting to one vector field in one cell. */
        virtual void limitField
        (
            dgField<vector>& field,
            const label cellID
        ) override;

public:

    /** \brief Runtime type information. */
    TypeName("TVBLimiter");

    /**
     * \brief Construct the TVB limiter.
     *
     * Required dictionary entries:
     * \verbatim
     * type   TVBLimiter;
     * fields (rho rhoU E);
     * \endverbatim
     *
     * Optional entries:
     * \verbatim
     * M                    50;
     * includeBoundaryFaces true;
     * tolerance            1e-10;
     * detector             TVBMinmod;
     * TVBMinmodCoeffs
     * {
     *     checkFields (rho rhoU E);
     *     M           50;
     * }
     * \endverbatim
     */
    TVBLimiter
    (
        const dictionary& dict,
        const dgGeomMesh& mesh
    );

    /** \brief Re-read limiter coefficients and rebuild shared base state. */
    virtual void read(const dictionary& dict) override;

    /** \brief Apply TVB limiting with an optional detector. */
    virtual void correct() override;
};

} // End namespace Foam

#endif

// ************************************************************************* //
