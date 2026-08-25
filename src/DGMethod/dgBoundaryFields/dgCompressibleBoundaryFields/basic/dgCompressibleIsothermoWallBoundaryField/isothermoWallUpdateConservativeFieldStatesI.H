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
    rhoPlus = rhoMinus;
    rhoUPlus = -rhoUMinus;
    EPlus = EMinus;
}


void dgCompressibleIsothermoWallBoundaryField::updateConservativeBCValue
(
    const label,
    const label,
    const label,
    const vector&,
    const scalar rhoMinus,
    const vector&,
    const scalar,
    scalar& rhoBC,
    vector& rhoUBC,
    scalar& EBC
) const
{
    const scalar rhoMinusSafe = max(rhoMinus, scalar(SMALL));
    const scalar heBC = thermo_.calcHeFromRhoT(rhoMinusSafe, TValue_);

    rhoBC = rhoMinus;
    rhoUBC = vector::zero;

    if (thermo_.heIsInternalEnergy())
    {
        EBC = rhoMinusSafe*heBC;
    }
    else
    {
        const scalar pBC = thermo_.eos().calcPFromRhoT(rhoMinusSafe, TValue_);
        EBC = rhoMinusSafe*heBC - pBC;
    }
}
