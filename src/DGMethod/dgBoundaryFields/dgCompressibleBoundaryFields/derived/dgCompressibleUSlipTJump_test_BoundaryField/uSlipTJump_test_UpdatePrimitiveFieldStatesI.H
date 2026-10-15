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
evaluateGradientMidImpl
(
    const BoundaryPoint& point,
    const GradientInput<GradUType>& minus,
    GradientOutput<GradUType>& mid
) const
{
    mid.rho = minus.rho;
    mid.U = minus.U;
    mid.T = minus.T;
    mid.p = minus.p;

    const scalar TBC =
        T_.gaussFields()[point.cellID]
            .faceField().midValueOnFace(point.faceLocalID, point.localGauss);

    dgCompressibleBoundaryState state;
    state.cellID = point.cellID;
    state.faceLocalID = point.faceLocalID;
    state.localGauss = point.localGauss;
    state.n = point.n;
    setCellCentreState(state);
    state.TBC = TBC;
    state.gradTMinus = minus.T;

    vector correctedGradT;
    if (TJumpModel_->calcGradT(state, TWall_, correctedGradT))
    {
        mid.T = correctedGradT;
    }

    state.gradUMinus = tensor(minus.U);
    state.gradTMinus = mid.T;
    const vector UMid =
        U_.gaussFields()[point.cellID]
            .faceField().midValueOnFace(point.faceLocalID, point.localGauss);

    tensor gradUFull;
    if (USlipModel_->calcGradU(state, UWall_, UMid, gradUFull))
    {
        if constexpr (std::is_same_v<GradUType, tensor>)
        {
            mid.U = gradUFull;
        }
        else if constexpr (std::is_same_v<GradUType, symmTensor>)
        {
            mid.U = symm(gradUFull);
        }
        else
        {
            mid.U = sph(gradUFull);
        }
    }
}


#define FOAM_U_SLIP_T_JUMP_TEST_PRIMITIVE_GRADIENT_BC(Type) \
void dgCompressibleUSlipTJump_test_BoundaryField:: \
evaluateGradientMid \
( \
    const BoundaryPoint& point, \
    const GradientInput<Type>& minus, \
    GradientOutput<Type>& mid \
) const \
{ \
    evaluateGradientMidImpl(point, minus, mid); \
}

FOAM_U_SLIP_T_JUMP_TEST_PRIMITIVE_GRADIENT_BC(tensor)
FOAM_U_SLIP_T_JUMP_TEST_PRIMITIVE_GRADIENT_BC(symmTensor)
FOAM_U_SLIP_T_JUMP_TEST_PRIMITIVE_GRADIENT_BC(sphericalTensor)

#undef FOAM_U_SLIP_T_JUMP_TEST_PRIMITIVE_GRADIENT_BC

// ************************************************************************* //
