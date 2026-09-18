void dgCompressibleAdiabaticWallBoundaryField::updateConservativeFieldStates
(
    const label,
    const label,
    const label,
    const vector&,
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
    rhoPlus = rhoMinus;
    rhoUPlus = -rhoUMinus;
    EPlus = EMinus;
    rhoBC = rhoMinus;
    rhoUBC = vector::zero;
    EBC = EMinus;
}
