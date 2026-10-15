void dgCompressibleUSlipTJumpBoundaryField::evaluateState
(
    const BoundaryPoint& point,
    const ConservativeState& minus,
    BoundaryStates& states
) const
{
    const auto& TFace = T_.gaussFields()[point.cellID].faceField();
    const label patchFaceID = dgMesh_.getLocalFaceID
    (
        TFace.globalFaceID(point.faceLocalID), patch_.index()
    );

    dgCompressibleBoundaryState state;
    state.cellID = point.cellID;
    state.faceLocalID = point.faceLocalID;
    state.localGauss = point.localGauss;
    state.n = point.n;
    state.normalDeltaCoeff = patch_.deltaCoeffs()[patchFaceID];
    state.rhoMinus = minus.rho;
    state.rhoUMinus = minus.rhoU;
    state.EMinus = minus.E;
    state.TBC = TFace.midValueOnFace(point.faceLocalID, point.localGauss);
    state.gradUMinus = thermo_.gradU().gaussFields()[point.cellID]
        .faceField().minusValueOnFace(point.faceLocalID, point.localGauss);
    // Match the surface temperature gradient used by the GPU slip evaluator.
    state.gradTMinus = thermo_.gradT().gaussFields()[point.cellID]
        .faceField().midValueOnFace(point.faceLocalID, point.localGauss);

    const scalar TBC = TJumpModel_->calcTJump(state, TWall_);
    state.TBC = TBC;
    const vector UBC = USlipModel_->calcUSlip(state, UWall_);

    // Retain interior density and energy and reflect normal momentum.
    const scalar normalMomentum = point.n & minus.rhoU;
    states.plus.rho = minus.rho;
    states.plus.rhoU = minus.rhoU - scalar(2)*normalMomentum*point.n;
    states.plus.E = minus.E;

    // The physical state is evaluated independently of the conservative mean.
    states.mid = dgBoundaryHelper::fromRhoTU(thermo_, minus.rho, TBC, UBC);
}
