void dgCompressibleUSlipTJumpBoundaryField::updateConservativeFieldStates
(
    const label cellID,
    const label faceLocalID,
    const label localGauss,
    const vector& n,
    const scalar rhoMinus,
    const vector& rhoUMinus,
    const scalar EMinus,
    scalar& rhoPlus,
    vector& rhoUPlus,
    scalar& EPlus,
    scalar& rhoBC,
    vector& rhoUBC,
    scalar& EBC
) const
{
    const auto& TFace = T_.gaussFields()[cellID].faceField();
    const label patchFaceID = dgMesh_.getLocalFaceID
    (
        TFace.globalFaceID(faceLocalID), patch_.index()
    );

    dgCompressibleBoundaryState state;
    state.cellID = cellID;
    state.faceLocalID = faceLocalID;
    state.localGauss = localGauss;
    state.n = n;
    state.normalDeltaCoeff = patch_.deltaCoeffs()[patchFaceID];
    state.rhoMinus = rhoMinus;
    state.rhoUMinus = rhoUMinus;
    state.EMinus = EMinus;
    state.TBC = TFace.midValueOnFace(faceLocalID, localGauss);
    state.gradUMinus = thermo_.gradU().gaussFields()[cellID]
        .faceField().minusValueOnFace(faceLocalID, localGauss);
    // Match the surface temperature gradient used by the GPU slip evaluator.
    state.gradTMinus = thermo_.gradT().gaussFields()[cellID]
        .faceField().midValueOnFace(faceLocalID, localGauss);

    const scalar TBC = TJumpModel_->calcTJump(state, TWall_);
    state.TBC = TBC;
    const vector UBC = USlipModel_->calcUSlip(state, UWall_);

    // Retain interior density and energy and reflect normal momentum.
    const scalar normalMomentum = n & rhoUMinus;
    rhoPlus = rhoMinus;
    rhoUPlus = rhoUMinus - scalar(2)*normalMomentum*n;
    EPlus = EMinus;

    // The physical state is evaluated independently of the conservative mean.
    rhoBC = rhoMinus;
    rhoUBC = rhoBC*UBC;
    const scalar heBC = thermo_.calcHeFromRhoT(rhoBC, TBC);
    EBC = rhoBC*(heBC + scalar(0.5)*magSqr(UBC));
    if (!thermo_.heIsInternalEnergy())
    {
        EBC -= thermo_.eos().calcPFromRhoT(rhoBC, TBC);
    }
}
