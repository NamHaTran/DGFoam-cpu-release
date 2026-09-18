void dgCompressibleUSlipTJumpBoundaryField::updateConservativeFieldStates
(
    const label,
    const label,
    const label,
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
    const scalar normalMomentum = n & rhoUMinus;
    const scalar rhoSafe = max(rhoMinus, scalar(1e-12));

    rhoPlus = rhoMinus;
    rhoUPlus = rhoUMinus - scalar(2)*normalMomentum*n;
    EPlus = EMinus;

    rhoBC = rhoMinus;
    rhoUBC = rhoUMinus - normalMomentum*n;
    EBC =
        EMinus
      - scalar(0.5)*normalMomentum*normalMomentum/rhoSafe;
}
