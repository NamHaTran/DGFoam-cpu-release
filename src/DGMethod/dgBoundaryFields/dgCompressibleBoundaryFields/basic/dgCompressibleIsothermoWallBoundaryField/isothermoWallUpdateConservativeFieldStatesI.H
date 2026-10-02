void dgCompressibleIsothermoWallBoundaryField::updateConservativeFieldStates
(
    const label cellID,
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
    // Ghost state: retain interior density and reflect wall-relative velocity.
    rhoPlus = rhoMinus;
    rhoUPlus = 2*rhoPlus*UWall_ - rhoUMinus;
    EPlus =
        EMinus
      + 2*(rhoPlus*magSqr(UWall_) - (UWall_ & rhoUMinus));

    // Backup: reconstruct BC density from owner-cell mean pressure.
    /*
    const scalar rhoMean =
        max(thermo_.rho().dof()[cellID].dof()[0], scalar(1e-12));
    const vector UMean = thermo_.rhoU().dof()[cellID].dof()[0]/rhoMean;
    const scalar EMean = thermo_.E().dof()[cellID].dof()[0];
    const scalar heMean = EMean/rhoMean - 0.5*magSqr(UMean);
    const scalar pMean =
        thermo_.calcPressureFromRhoHe(cellID, rhoMean, heMean);
    const scalar pBC = pMean;
    rhoBC = thermo_.eos().calcRhoFromPT(pBC, TWall_);
    */

    // BC state: retain interior density at the prescribed wall temperature.
    rhoBC = rhoMinus;
    rhoUBC = rhoBC*UWall_;
    const scalar heBC = thermo_.calcHeFromRhoT(rhoBC, TWall_);
    EBC = rhoBC*(heBC + 0.5*magSqr(UWall_));
    if (!thermo_.heIsInternalEnergy())
    {
        const scalar pBC = thermo_.eos().calcPFromRhoT(rhoBC, TWall_);
        EBC -= pBC;
    }
}
