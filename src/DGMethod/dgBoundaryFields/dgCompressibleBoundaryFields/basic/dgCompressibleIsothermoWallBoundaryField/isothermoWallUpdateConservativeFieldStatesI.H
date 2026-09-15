void dgCompressibleIsothermoWallBoundaryField::updateConservativeGhostState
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
    rhoPlus = rhoMinus;//2*rhoBC_ - rhoMinus;
    rhoUPlus = -rhoUMinus;//2*rhoUBC_ - rhoUMinus;
    EPlus = EMinus;//2*EBC_ - EMinus;
}


void dgCompressibleIsothermoWallBoundaryField::updateConservativeBCValue
(
    const label,
    const label,
    const label,
    const vector&,
    const scalar,
    const vector&,
    const scalar,
    scalar& rhoBC,
    vector& rhoUBC,
    scalar& EBC
) const
{
    rhoBC = rhoBC_;
    rhoUBC = rhoUBC_;
    EBC = EBC_;
}
