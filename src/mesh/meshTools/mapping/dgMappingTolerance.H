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

Description
    Precision-dependent roundoff bounds and scaled solves for cell mappings.

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgMappingTolerance_H
#define Foam_dgMappingTolerance_H

#include "List.H"
#include "vector.H"
#include "tensor.H"

#include <cmath>
#include <limits>

namespace Foam
{
namespace dgMapping
{

/**
 * \brief Bound accumulated rounding error for a sequence of scalar operations.
 * \param operations Number of rounded operations contributing to the result.
 * \return Higham's gamma_n bound n*epsilon/(1-n*epsilon).
 */
inline scalar roundoff(const label operations)
{
    const scalar error = operations*std::numeric_limits<scalar>::epsilon();
    return error/(scalar(1) - error);
}

/**
 * \brief Bound local physical residuals separately in each coordinate.
 *
 * Coordinates are translated by the first vertex before evaluating the map.
 * The scale uses local vertex distances and the target distance, preserving
 * the cell's units and avoiding a domain-size or unit-length tolerance floor.
 *
 * \param x Physical target point.
 * \param vertices Ordered physical cell vertices.
 */
inline vector residualTolerance(const vector& x, const List<vector>& vertices)
{
    vector scale(cmptMag(x - vertices[0]));
    forAll(vertices, vertexI)
    {
        const vector distance(cmptMag(vertices[vertexI] - vertices[0]));
        for (direction cmpt = 0; cmpt < vector::nComponents; ++cmpt)
        {
            scale[cmpt] = max(scale[cmpt], distance[cmpt]);
        }
    }
    // Shape products and their accumulation contribute four operations/vertex.
    return roundoff(4*vertices.size())*scale;
}

/** \brief Test all physical residual components against their roundoff bounds. */
inline bool converged(const vector& residual, const vector& tolerance)
{
    return
        std::isfinite(residual.x())
     && std::isfinite(residual.y())
     && std::isfinite(residual.z())
     && std::fabs(residual.x()) <= tolerance.x()
     && std::fabs(residual.y()) <= tolerance.y()
     && std::fabs(residual.z()) <= tolerance.z();
}

/**
 * \brief Solve a mapping Jacobian after equilibrating its rows and columns.
 *
 * Degeneracy is tested using a dimensionless determinant and scalar epsilon.
 * Row scaling removes physical coordinate units and aspect ratios; column
 * scaling removes reference-direction scaling. The inverse therefore avoids
 * cubing the physical cell size in its determinant.
 *
 * \param J Physical Jacobian.
 * \param rhs Physical residual or displacement.
 * \param solution Reference-space correction on success.
 * \return False for non-finite, unresolved, or singular systems.
 */
inline bool solveJacobian(const tensor& J, const vector& rhs, vector& solution)
{
    const vector rowScale
    (
        max(max(mag(J.xx()), mag(J.xy())), mag(J.xz())),
        max(max(mag(J.yx()), mag(J.yy())), mag(J.yz())),
        max(max(mag(J.zx()), mag(J.zy())), mag(J.zz()))
    );
    for (direction cmpt = 0; cmpt < vector::nComponents; ++cmpt)
    {
        if (!std::isfinite(rowScale[cmpt]) || rowScale[cmpt] <= scalar(0))
        {
            return false;
        }
    }
    const tensor rowNormalized
    (
        J.xx()/rowScale.x(), J.xy()/rowScale.x(), J.xz()/rowScale.x(),
        J.yx()/rowScale.y(), J.yy()/rowScale.y(), J.yz()/rowScale.y(),
        J.zx()/rowScale.z(), J.zy()/rowScale.z(), J.zz()/rowScale.z()
    );
    const vector scale
    (
        max(max(mag(rowNormalized.xx()), mag(rowNormalized.yx())), mag(rowNormalized.zx())),
        max(max(mag(rowNormalized.xy()), mag(rowNormalized.yy())), mag(rowNormalized.zy())),
        max(max(mag(rowNormalized.xz()), mag(rowNormalized.yz())), mag(rowNormalized.zz()))
    );
    for (direction cmpt = 0; cmpt < vector::nComponents; ++cmpt)
    {
        if (!std::isfinite(scale[cmpt]) || scale[cmpt] <= scalar(0))
        {
            return false;
        }
    }
    const tensor normalized
    (
        rowNormalized.xx()/scale.x(), rowNormalized.xy()/scale.y(), rowNormalized.xz()/scale.z(),
        rowNormalized.yx()/scale.x(), rowNormalized.yy()/scale.y(), rowNormalized.yz()/scale.z(),
        rowNormalized.zx()/scale.x(), rowNormalized.zy()/scale.y(), rowNormalized.zz()/scale.z()
    );
    const scalar determinant = det(normalized);
    if (!std::isfinite(determinant) || mag(determinant) <= roundoff(9))
    {
        return false;
    }
    const vector scaledRhs(cmptDivide(rhs, rowScale));
    const vector scaledSolution(inv(normalized) & scaledRhs);
    solution = cmptDivide(scaledSolution, scale);
    return
        std::isfinite(solution.x())
     && std::isfinite(solution.y())
     && std::isfinite(solution.z());
}

/** \brief Compare reference points using scalar precision and coordinate scale. */
inline bool sameReferencePoint(const vector& a, const vector& b)
{
    vector scale(vector::one);
    for (direction cmpt = 0; cmpt < vector::nComponents; ++cmpt)
    {
        scale[cmpt] = max(scale[cmpt], max(mag(a[cmpt]), mag(b[cmpt])));
    }
    return converged(a - b, roundoff(4*vector::nComponents)*scale);
}

} // End namespace dgMapping
} // End namespace Foam

#endif

// ************************************************************************* //
