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
DGF_ADD_TO_RUNTIME_SELECTION_AND_MODEL_ID_TABLE
(
    dgCompressibleBoundaryField,
    dgCompressibleZeroGradientBoundaryField,
    dictionary,
    dgCompressibleBoundaryFamily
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
updatePrimitiveGradientBCValue
(
    const label,
    const label,
    const label,
    const vector& n,
    const vector& gradRhoMinus,
    const tensor& gradUMinus,
    const vector& gradTMinus,
    const vector& gradPMinus,
    vector& gradRhoBC,
    tensor& gradUBC,
    vector& gradTBC,
    vector& gradPBC
) const
{
    gradRhoBC = removeNormalGradient(gradRhoMinus, n);
    gradUBC = gradUMinus - (gradUMinus & n)*n;
    gradTBC = removeNormalGradient(gradTMinus, n);
    gradPBC = removeNormalGradient(gradPMinus, n);
}


void dgCompressibleZeroGradientBoundaryField::
updatePrimitiveGradientBCValue
(
    const label,
    const label,
    const label,
    const vector& n,
    const vector& gradRhoMinus,
    const symmTensor& gradUMinus,
    const vector& gradTMinus,
    const vector& gradPMinus,
    vector& gradRhoBC,
    symmTensor& gradUBC,
    vector& gradTBC,
    vector& gradPBC
) const
{
    const tensor tangentialProjector = tensor::I - sqr(n);

    gradRhoBC = removeNormalGradient(gradRhoMinus, n);
    gradUBC = symm
    (
        tangentialProjector
      & tensor(gradUMinus)
      & tangentialProjector
    );
    gradTBC = removeNormalGradient(gradTMinus, n);
    gradPBC = removeNormalGradient(gradPMinus, n);
}


void dgCompressibleZeroGradientBoundaryField::
updatePrimitiveGradientBCValue
(
    const label,
    const label,
    const label,
    const vector& n,
    const vector& gradRhoMinus,
    const sphericalTensor&,
    const vector& gradTMinus,
    const vector& gradPMinus,
    vector& gradRhoBC,
    sphericalTensor& gradUBC,
    vector& gradTBC,
    vector& gradPBC
) const
{
    gradRhoBC = removeNormalGradient(gradRhoMinus, n);
    gradUBC = sphericalTensor(Zero);
    gradTBC = removeNormalGradient(gradTMinus, n);
    gradPBC = removeNormalGradient(gradPMinus, n);
}

} // End namespace Foam

// ************************************************************************* //
