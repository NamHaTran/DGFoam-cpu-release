// Passive-scalar conservative-gradient-to-primitive-gradient closure:
//
//     grad(s) = (SRhos - s*SRho)/rho
const GaussField<scalar>& passiveGradientRhoG =
    stateFields.conservative.rho().gaussFields()[cellI];
const GaussField<scalar>& passiveGradientSG =
    stateFields.primitive.additionalFields().lookup<scalar>("s")
        .gaussFields()[cellI];
const GaussField<vector>& passiveSRhoG =
    stateFields.conservativeGrad.rho().gaussFields()[cellI];
const GaussField<vector>& passiveSRhosG =
    stateFields.conservativeGrad.additionalFields().lookup<vector>("SRhos")
        .gaussFields()[cellI];
GaussField<vector>& passiveGradSG =
    stateFields.primitiveGrad.additionalFields().lookup<vector>("gradS")
        .gaussFields()[cellI];

dg::assign
(
    passiveGradSG,
    (
        dg::expr(passiveSRhosG)
      - dg::expr(passiveGradientSG)*dg::expr(passiveSRhoG)
    )/dg::expr(passiveGradientRhoG)
);

// The current boundary infrastructure stores both ghost and physical-middle
// gradient traces. The scalar diffusive term consumes the middle trace
// directly, so apply the active compressible boundary model after grad(s) has
// been reconstructed from the projected conservative gradients.
faceGaussField<vector>& passiveGradSFace = passiveGradSG.faceField();

for (label faceI = 0; faceI < passiveGradSFace.nFaces(); ++faceI)
{
    if
    (
        !passiveGradSFace.isBoundary(faceI)
     || passiveGradSFace.isProcessorPatch(faceI)
    )
    {
        continue;
    }

    const label patchID = passiveGradSFace.getOwnerPatchID(faceI);

    if (compressibleBC->conditionIndex(patchID) < 0)
    {
        continue;
    }

    const dgCompressibleBoundaryField& boundaryCondition =
        compressibleBC->boundaryField(patchID);
    const vector& normal = passiveGradSFace.normals()[faceI];

    for
    (
        label gaussI = 0;
        gaussI < passiveGradSFace.nGaussPerFace();
        ++gaussI
    )
    {
        boundaryCondition.updateAdditionalGradFieldStates
        (
            normal,
            passiveGradSFace.minusValueOnFace(faceI, gaussI),
            passiveGradSFace.plusValueOnFace(faceI, gaussI),
            passiveGradSFace.midValueOnFace(faceI, gaussI)
        );
    }
}
