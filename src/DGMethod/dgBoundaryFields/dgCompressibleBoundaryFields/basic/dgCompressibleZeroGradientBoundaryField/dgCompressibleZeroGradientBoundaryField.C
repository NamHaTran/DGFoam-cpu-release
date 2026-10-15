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

#include "dgCompressibleZeroGradientBoundaryField.H"

namespace Foam
{

defineTypeNameAndDebug(dgCompressibleZeroGradientBoundaryField, 0);
DGF_REGISTER_MODEL
(
    dgCompressibleBoundaryField,
    dgCompressibleZeroGradientBoundaryField,
    dictionary
);

dgCompressibleZeroGradientBoundaryField::dgCompressibleZeroGradientBoundaryField
(
    const fvPatch& patch,
    const dgGeomMesh& dgMesh,
    const dgThermoConservative& thermo,
    const dictionary& dict
)
:
    dgCompressibleBoundaryField(patch, dgMesh, thermo, dict)
{}


namespace
{
inline vector removeNormalGradient
(
    const vector& gradient,
    const vector& n
)
{
    return gradient - (n & gradient)*n;
}
}


void dgCompressibleZeroGradientBoundaryField::
evaluateGradientMid
(
    const BoundaryPoint& point,
    const GradientInput<tensor>& minus,
    GradientOutput<tensor>& mid
) const
{
    mid.rho = removeNormalGradient(minus.rho, point.n);
    mid.U = minus.U - (minus.U & point.n)*point.n;
    mid.T = removeNormalGradient(minus.T, point.n);
    mid.p = removeNormalGradient(minus.p, point.n);
}


void dgCompressibleZeroGradientBoundaryField::
evaluateGradientMid
(
    const BoundaryPoint& point,
    const GradientInput<symmTensor>& minus,
    GradientOutput<symmTensor>& mid
) const
{
    const tensor tangentialProjector = tensor::I - sqr(point.n);

    mid.rho = removeNormalGradient(minus.rho, point.n);
    mid.U = symm
    (
        tangentialProjector
      & tensor(minus.U)
      & tangentialProjector
    );
    mid.T = removeNormalGradient(minus.T, point.n);
    mid.p = removeNormalGradient(minus.p, point.n);
}


void dgCompressibleZeroGradientBoundaryField::
evaluateGradientMid
(
    const BoundaryPoint& point,
    const GradientInput<sphericalTensor>& minus,
    GradientOutput<sphericalTensor>& mid
) const
{
    mid.rho = removeNormalGradient(minus.rho, point.n);
    mid.U = sphericalTensor(Zero);
    mid.T = removeNormalGradient(minus.T, point.n);
    mid.p = removeNormalGradient(minus.p, point.n);
}

} // End namespace Foam

// ************************************************************************* //
