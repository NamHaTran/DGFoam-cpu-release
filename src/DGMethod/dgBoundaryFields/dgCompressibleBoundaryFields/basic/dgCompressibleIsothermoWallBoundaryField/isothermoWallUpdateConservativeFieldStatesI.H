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
    const scalar,
    const vector&,
    const scalar,
    scalar& rhoBC,
    vector& rhoUBC,
    scalar& EBC
) const
{
    const scalar rhoMean =
        max(thermo_.rho().dof()[cellID].dof()[0], scalar(SMALL));
    const vector UMean = thermo_.rhoU().dof()[cellID].dof()[0]/rhoMean;
    const scalar heMean =
        thermo_.E().dof()[cellID].dof()[0]/rhoMean - 0.5*magSqr(UMean);
    const scalar pMean =
        thermo_.calcPressureFromRhoHe(cellID, rhoMean, heMean);
    const scalar pBC = pMean;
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
