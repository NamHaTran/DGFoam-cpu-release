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
    const label cellID,
    const label,
    const label,
    const vector&,
    const scalar rhoMinus,
    const vector& rhoUMinus,
    const scalar EMinus,
    scalar& rhoBC,
    vector& rhoUBC,
    scalar& EBC
) const
{
#if 0 // Retained for comparison with the pressure-preserving wall state.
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
#endif

    const scalar rhoPlus = max(rhoMinus, scalar(SMALL));
    const vector UPlus = -rhoUMinus/rhoPlus;
    const scalar hePlus = EMinus/rhoPlus - 0.5*magSqr(UPlus);
    const scalar pPlus =
        thermo_.calcPressureFromRhoHe(cellID, rhoPlus, hePlus);
    const scalar pBC = pPlus;
    const scalar TBC = TValue_;

    rhoBC = thermo_.eos().calcRhoFromPT(pBC, TBC);
    rhoUBC = vector::zero;

    const scalar heBC = thermo_.calcHeFromRhoT(rhoBC, TBC);

    if (thermo_.heIsInternalEnergy())
    {
        EBC = rhoBC*heBC;
    }
    else
    {
        EBC = rhoBC*heBC - pBC;
    }
}
