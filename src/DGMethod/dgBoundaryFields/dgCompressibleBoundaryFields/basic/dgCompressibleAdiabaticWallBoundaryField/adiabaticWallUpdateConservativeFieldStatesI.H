void dgCompressibleAdiabaticWallBoundaryField::updateConservativeGhostState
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
    scalar& EPlus
) const
{
    rhoPlus = rhoMinus;
    rhoUPlus = -rhoUMinus;
    EPlus = EMinus;
}


void dgCompressibleAdiabaticWallBoundaryField::updateConservativeBCValue
(
    const label,
    const label,
    const label,
    const vector&,
    const scalar rhoMinus,
    const vector&,
    const scalar EMinus,
    scalar& rhoBC,
    vector& rhoUBC,
    scalar& EBC
) const
{
    rhoBC = rhoMinus;
    rhoUBC = vector::zero;
    EBC = EMinus;
}
