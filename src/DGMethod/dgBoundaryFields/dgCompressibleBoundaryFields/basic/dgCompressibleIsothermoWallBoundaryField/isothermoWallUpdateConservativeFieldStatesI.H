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
    const scalar rhoSafe = max(rhoMinus, scalar(SMALL));
    const vector UMinus = rhoUMinus/rhoSafe;
    const scalar heMinus = EMinus/rhoSafe - 0.5*magSqr(UMinus);
    const scalar TMinus =
        thermo_.calcTemperatureFromRhoHe(cellID, rhoSafe, heMinus);
    const scalar pMinus =
        thermo_.calcPressureFromRhoHe(cellID, rhoSafe, heMinus);

    rhoBC = thermo_.eos().calcRhoFromPT(pMinus, TWall_);
    rhoUBC = rhoBC*UWall_;
    const scalar heBC = thermo_.calcHeFromRhoT(rhoBC, TWall_);
    EBC = rhoBC*(heBC + 0.5*magSqr(UWall_));
    if (!thermo_.heIsInternalEnergy())
    {
        EBC -= pMinus;
    }

    rhoPlus = rhoMinus;
    const vector UPlus = 2*UWall_ - UMinus;
    rhoUPlus = rhoPlus*UPlus;
    const scalar hePlus = thermo_.calcHeFromRhoT(rhoPlus, TMinus);
    EPlus = rhoPlus*(hePlus + 0.5*magSqr(UPlus));
    if (!thermo_.heIsInternalEnergy())
    {
        EPlus -= pMinus;
    }
}
