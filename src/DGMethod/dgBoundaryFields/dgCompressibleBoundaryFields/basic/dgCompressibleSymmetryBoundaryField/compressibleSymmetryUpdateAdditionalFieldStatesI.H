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

File
    compressibleSymmetryUpdateAdditionalFieldStatesI.H

Description
    Symmetry transformations for additional fields and their gradients.
    Included inside namespace Foam by dgCompressibleSymmetryBoundaryField.C.

\*---------------------------------------------------------------------------*/

// * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace
{

/**
 * \brief Copy an additional scalar into the ghost state.
 */
inline scalar symmetryAdditionalPlus
(
    const scalar minus,
    const vector&
)
{
    return minus;
}

/**
 * \brief Reflect an additional vector across the plane with unit normal n.
 */
inline vector symmetryAdditionalPlus
(
    const vector& minus,
    const vector& n
)
{
    return minus - 2.0*(n & minus)*n;
}

/**
 * \brief Reflect both indices of an additional tensor using the unit normal n.
 */
inline tensor symmetryAdditionalPlus
(
    const tensor& minus,
    const vector& n
)
{
    const tensor reflection(tensor::I - 2.0*sqr(n));
    return reflection & minus & reflection;
}

/**
 * \brief Set the reflected ghost value and arithmetic middle value.
 */
template<class Type>
void assignSymmetryAdditionalField
(
    const vector& n,
    const Type& minus,
    Type& plus,
    Type& mid
)
{
    plus = symmetryAdditionalPlus(minus, n);
    mid = scalar(0.5)*(minus + plus);
}
}


// * * * * * * * * * * * * * *  Member Functions * * * * * * * * * * * * * * //

/**
 * \brief Set the additional ghost state and the arithmetic middle state.
 */
void dgCompressibleSymmetryBoundaryField::updateAdditionalFieldGhostState
(
    const word&,
    const label,
    const label,
    const label,
    const vector& n,
    const scalar& minus,
    scalar& plus,
    scalar& mid
) const
{
    assignSymmetryAdditionalField(n, minus, plus, mid);
}


/**
 * \brief Reflect the additional gradient using the outward unit normal.
 */
void dgCompressibleSymmetryBoundaryField::updateAdditionalGradientGhostState
(
    const vector& n,
    const vector& minus,
    vector& plus
) const
{
    plus = minus - 2.0*(n & minus)*n;
}


/**
 * \brief Reflect the additional gradient using the outward unit normal.
 */
void dgCompressibleSymmetryBoundaryField::updateAdditionalGradientGhostState
(
    const vector& n,
    const tensor& minus,
    tensor& plus
) const
{
    const tensor reflection(tensor::I - 2.0*sqr(n));
    plus = reflection & minus & reflection;
}


/**
 * \brief Project the additional gradient onto the boundary tangent plane.
 */
void dgCompressibleSymmetryBoundaryField::updateAdditionalGradientBCValue
(
    const vector& n,
    const vector& minus,
    vector& BCValue
) const
{
    BCValue = minus - (n & minus)*n;
}


/**
 * \brief Project the additional gradient onto the boundary tangent plane.
 */
void dgCompressibleSymmetryBoundaryField::updateAdditionalGradientBCValue
(
    const vector& n,
    const tensor& minus,
    tensor& BCValue
) const
{
    const tensor projection(tensor::I - sqr(n));
    BCValue = projection & minus & projection;
}


/**
 * \brief Set the additional ghost state and the arithmetic middle state.
 */
void dgCompressibleSymmetryBoundaryField::updateAdditionalFieldGhostState
(
    const word&,
    const label cellID,
    const label faceLocalID,
    const label localGauss,
    const vector& n,
    const vector& minus,
    vector& plus,
    vector& mid
) const
{
    assignSymmetryAdditionalField(n, minus, plus, mid);

    if
    (
        weakEnforce_
     && useWeakGhostState(n, interiorMomentum(cellID, faceLocalID, localGauss))
    )
    {
        plus = minus - (n & minus)*n;
    }
}


/**
 * \brief Set the additional ghost state and the arithmetic middle state.
 */
void dgCompressibleSymmetryBoundaryField::updateAdditionalFieldGhostState
(
    const word&,
    const label cellID,
    const label faceLocalID,
    const label localGauss,
    const vector& n,
    const tensor& minus,
    tensor& plus,
    tensor& mid
) const
{
    assignSymmetryAdditionalField(n, minus, plus, mid);

    if
    (
        weakEnforce_
     && useWeakGhostState(n, interiorMomentum(cellID, faceLocalID, localGauss))
    )
    {
        const tensor projection(tensor::I - sqr(n));
        plus = projection & minus & projection;
    }
}

// ************************************************************************* //
