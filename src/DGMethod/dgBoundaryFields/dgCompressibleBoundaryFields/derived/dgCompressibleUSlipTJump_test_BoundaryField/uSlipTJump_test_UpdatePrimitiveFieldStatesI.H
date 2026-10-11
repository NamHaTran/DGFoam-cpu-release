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
    uSlipTJump_test_UpdatePrimitiveFieldStatesI.H

Description
    Velocity-slip and temperature-jump test boundary, cloned from USlipTJump.

\*---------------------------------------------------------------------------*/

template<class GradUType>
inline void dgCompressibleUSlipTJump_test_BoundaryField::
updatePrimitiveGradFieldBCValue
(
    const label cellID,
    const label faceLocalID,
    const label localGauss,
    const vector& n,
    const vector& gradRhoMinus,
    const GradUType& gradUMinus,
    const vector& gradTMinus,
    const vector& gradPMinus,
    vector& gradRhoBC,
    GradUType& gradUBC,
    vector& gradTBC,
    vector& gradPBC
) const
{
    gradRhoBC = gradRhoMinus;
    gradUBC = gradUMinus;
    gradTBC = gradTMinus;
    gradPBC = gradPMinus;

    const scalar TBC =
        T_.gaussFields()[cellID]
            .faceField().midValueOnFace(faceLocalID, localGauss);

    dgCompressibleBoundaryState state;
    state.cellID = cellID;
    state.faceLocalID = faceLocalID;
    state.localGauss = localGauss;
    state.n = n;
    setCellCentreState(state);
    state.TBC = TBC;
    state.gradTMinus = gradTMinus;

    vector correctedGradT;
    if (TJumpModel_->calcGradT(state, TWall_, correctedGradT))
    {
        gradTBC = correctedGradT;
    }

    state.gradUMinus = tensor(gradUMinus);
    state.gradTMinus = gradTBC;
    const vector UMid =
        U_.gaussFields()[cellID]
            .faceField().midValueOnFace(faceLocalID, localGauss);

    tensor gradUFull;
    if (USlipModel_->calcGradU(state, UWall_, UMid, gradUFull))
    {
        if constexpr (std::is_same_v<GradUType, tensor>)
        {
            gradUBC = gradUFull;
        }
        else if constexpr (std::is_same_v<GradUType, symmTensor>)
        {
            gradUBC = symm(gradUFull);
        }
        else
        {
            gradUBC = sph(gradUFull);
        }
    }
}


#define FOAM_U_SLIP_T_JUMP_TEST_PRIMITIVE_GRADIENT_BC(Type) \
void dgCompressibleUSlipTJump_test_BoundaryField:: \
updatePrimitiveGradientBCValue \
( \
    const label cellID, \
    const label faceLocalID, \
    const label localGauss, \
    const vector& n, \
    const vector& gradRhoMinus, \
    const Type& gradUMinus, \
    const vector& gradTMinus, \
    const vector& gradPMinus, \
    vector& gradRhoBC, \
    Type& gradUBC, \
    vector& gradTBC, \
    vector& gradPBC \
) const \
{ \
    updatePrimitiveGradFieldBCValue \
    ( \
        cellID, faceLocalID, localGauss, n, \
        gradRhoMinus, gradUMinus, gradTMinus, gradPMinus, \
        gradRhoBC, gradUBC, gradTBC, gradPBC \
    ); \
}

FOAM_U_SLIP_T_JUMP_TEST_PRIMITIVE_GRADIENT_BC(tensor)
FOAM_U_SLIP_T_JUMP_TEST_PRIMITIVE_GRADIENT_BC(symmTensor)
FOAM_U_SLIP_T_JUMP_TEST_PRIMITIVE_GRADIENT_BC(sphericalTensor)

#undef FOAM_U_SLIP_T_JUMP_TEST_PRIMITIVE_GRADIENT_BC

// ************************************************************************* //
