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
    compressibleSymmetryUpdatePrimitiveFieldStatesI.H

Description
    Symmetry transformations for primitive-variable gradients.
    Included inside namespace Foam by dgCompressibleSymmetryBoundaryField.C.

\*---------------------------------------------------------------------------*/

// * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace
{

/**
 * \brief Reflect both indices of a full velocity-gradient tensor.
 */
inline tensor symmetryGradientGhostState
(
    const tensor& value,
    const vector& n,
    const bool weak
)
{
    const tensor transform(tensor::I - (weak ? 1.0 : 2.0)*sqr(n));
    return transform & value & transform;
}

/**
 * \brief Reflect a symmetric velocity gradient and retain symmetric storage.
 */
inline symmTensor symmetryGradientGhostState
(
    const symmTensor& value,
    const vector& n,
    const bool weak
)
{
    const tensor transform(tensor::I - (weak ? 1.0 : 2.0)*sqr(n));
    return symm(transform & tensor(value) & transform);
}

/**
 * \brief Preserve a spherical velocity gradient under two-sided reflection.
 */
inline sphericalTensor symmetryGradientGhostState
(
    const sphericalTensor& value,
    const vector&,
    const bool
)
{
    return value;
}

/**
 * \brief Reflect scalar and velocity gradients using the outward unit normal.
 */
template<class GradUType>
void assignSymmetryPrimitiveGradientGhostState
(
    const vector& n,
    const bool weak,
    const vector& gradRhoMinus,
    const GradUType& gradUMinus,
    const vector& gradTMinus,
    const vector& gradPMinus,
    vector& gradRhoPlus,
    GradUType& gradUPlus,
    vector& gradTPlus,
    vector& gradPPlus
)
{
    gradRhoPlus = gradRhoMinus - 2.0*(n & gradRhoMinus)*n;
    gradUPlus = symmetryGradientGhostState(gradUMinus, n, weak);
    gradTPlus = gradTMinus - 2.0*(n & gradTMinus)*n;
    gradPPlus = gradPMinus - 2.0*(n & gradPMinus)*n;
}

/**
 * \brief Project both indices of a full velocity gradient onto the tangent plane.
 */
inline tensor symmetryGradientBCValue(const tensor& value, const vector& n)
{
    const tensor projection(tensor::I - sqr(n));
    return projection & value & projection;
}

/**
 * \brief Project a symmetric velocity gradient and retain symmetric storage.
 */
inline symmTensor symmetryGradientBCValue
(
    const symmTensor& value,
    const vector& n
)
{
    const tensor projection(tensor::I - sqr(n));
    return symm(projection & tensor(value) & projection);
}

/**
 * \brief Project primitive gradients using the outward unit normal.
 */
template<class GradUType>
void assignSymmetryPrimitiveGradientBCValue
(
    const vector& n,
    const vector& gradRhoMinus,
    const GradUType& gradUMinus,
    const vector& gradTMinus,
    const vector& gradPMinus,
    vector& gradRhoBC,
    GradUType& gradUBC,
    vector& gradTBC,
    vector& gradPBC
)
{
    gradRhoBC = gradRhoMinus - (n & gradRhoMinus)*n;
    gradUBC = symmetryGradientBCValue(gradUMinus, n);
    gradTBC = gradTMinus - (n & gradTMinus)*n;
    gradPBC = gradPMinus - (n & gradPMinus)*n;
}
}


// * * * * * * * * * * * * * *  Member Functions * * * * * * * * * * * * * * //

/**
 * \brief Apply symmetry reflection to the primitive gradients.
 */
void dgCompressibleSymmetryBoundaryField::updatePrimitiveGradientGhostState
(
    const label cellID, const label faceLocalID, const label localGauss,
    const vector& n,
    const vector& gradRhoMinus, const tensor& gradUMinus,
    const vector& gradTMinus, const vector& gradPMinus,
    vector& gradRhoPlus, tensor& gradUPlus,
    vector& gradTPlus, vector& gradPPlus
) const
{
    assignSymmetryPrimitiveGradientGhostState
    (
        n, weakEnforce_ && useWeakGhostState
        (
            n, interiorMomentum(cellID, faceLocalID, localGauss)
        ),
        gradRhoMinus, gradUMinus, gradTMinus, gradPMinus,
        gradRhoPlus, gradUPlus, gradTPlus, gradPPlus
    );
}


/**
 * \brief Apply symmetry reflection to the primitive gradients.
 */
void dgCompressibleSymmetryBoundaryField::updatePrimitiveGradientGhostState
(
    const label cellID, const label faceLocalID, const label localGauss,
    const vector& n,
    const vector& gradRhoMinus, const symmTensor& gradUMinus,
    const vector& gradTMinus, const vector& gradPMinus,
    vector& gradRhoPlus, symmTensor& gradUPlus,
    vector& gradTPlus, vector& gradPPlus
) const
{
    assignSymmetryPrimitiveGradientGhostState
    (
        n, weakEnforce_ && useWeakGhostState
        (
            n, interiorMomentum(cellID, faceLocalID, localGauss)
        ),
        gradRhoMinus, gradUMinus, gradTMinus, gradPMinus,
        gradRhoPlus, gradUPlus, gradTPlus, gradPPlus
    );
}


/**
 * \brief Apply symmetry reflection to the primitive gradients.
 */
void dgCompressibleSymmetryBoundaryField::updatePrimitiveGradientGhostState
(
    const label, const label, const label, const vector& n,
    const vector& gradRhoMinus, const sphericalTensor& gradUMinus,
    const vector& gradTMinus, const vector& gradPMinus,
    vector& gradRhoPlus, sphericalTensor& gradUPlus,
    vector& gradTPlus, vector& gradPPlus
) const
{
    assignSymmetryPrimitiveGradientGhostState
    (
        n, false, gradRhoMinus, gradUMinus, gradTMinus, gradPMinus,
        gradRhoPlus, gradUPlus, gradTPlus, gradPPlus
    );
}


/**
 * \brief Apply tangential projection to the primitive boundary gradients.
 */
void dgCompressibleSymmetryBoundaryField::updatePrimitiveGradientBCValue
(
    const label, const label, const label, const vector& n,
    const vector& gradRhoMinus, const tensor& gradUMinus,
    const vector& gradTMinus, const vector& gradPMinus,
    vector& gradRhoBC, tensor& gradUBC,
    vector& gradTBC, vector& gradPBC
) const
{
    assignSymmetryPrimitiveGradientBCValue
    (
        n, gradRhoMinus, gradUMinus, gradTMinus, gradPMinus,
        gradRhoBC, gradUBC, gradTBC, gradPBC
    );
}


/**
 * \brief Apply tangential projection to the primitive boundary gradients.
 */
void dgCompressibleSymmetryBoundaryField::updatePrimitiveGradientBCValue
(
    const label, const label, const label, const vector& n,
    const vector& gradRhoMinus, const symmTensor& gradUMinus,
    const vector& gradTMinus, const vector& gradPMinus,
    vector& gradRhoBC, symmTensor& gradUBC,
    vector& gradTBC, vector& gradPBC
) const
{
    assignSymmetryPrimitiveGradientBCValue
    (
        n, gradRhoMinus, gradUMinus, gradTMinus, gradPMinus,
        gradRhoBC, gradUBC, gradTBC, gradPBC
    );
}

// ************************************************************************* //
