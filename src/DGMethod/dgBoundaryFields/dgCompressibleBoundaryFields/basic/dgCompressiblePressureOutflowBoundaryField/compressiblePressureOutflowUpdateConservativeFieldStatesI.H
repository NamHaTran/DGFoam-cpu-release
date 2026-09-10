void dgCompressiblePressureOutflowBoundaryField::updateConservativeGhostState
(
    const label cellID,
    const label,
    const label,
    const vector& n,
    const scalar rhoMinus,
    const vector& rhoUMinus,
    const scalar EMinus,
    scalar& rhoPlus,
    vector& rhoUPlus,
    scalar& EPlus
) const
{
    const scalar rhoMinusSafe = max(rhoMinus, scalar(SMALL));
    const vector UMinus = rhoUMinus/rhoMinusSafe;
    const scalar kMinus = 0.5*magSqr(UMinus);
    const scalar heMinus = EMinus/rhoMinusSafe - kMinus;
    const scalar aMinus =
        max(thermo_.calcSpeedOfSoundFromRhoHe(cellID, rhoMinusSafe, heMinus), scalar(SMALL));
    const scalar machMinus = mag(n & UMinus)/aMinus;

    if (machMinus >= subsonicMachThreshold_)
    {
        rhoPlus = rhoMinus;
        rhoUPlus = rhoUMinus;
        EPlus = EMinus;
        return;
    }

    rhoPlus = rhoMinus;
    rhoUPlus = rhoUMinus;
    const scalar pMinus =
        thermo_.calcPressureFromRhoHe(cellID, rhoMinusSafe, heMinus);
    const scalar pPlus =
        (2*pValue_ - pMinus <= 0) ? pValue_ : (2*pValue_ - pMinus);
    EPlus = pressureVelocityToConservativeEnergy
    (
        pPlus,
        rhoMinusSafe,
        UMinus
    );
}


void dgCompressiblePressureOutflowBoundaryField::updateConservativeBCValue
(
    const label cellID,
    const label faceLocalID,
    const label localGauss,
    const vector& n,
    const scalar rhoMinus,
    const vector& rhoUMinus,
    const scalar EMinus,
    scalar& rhoBC,
    vector& rhoUBC,
    scalar& EBC
) const
{
    updateConservativeGhostState
    (
        cellID,
        faceLocalID,
        localGauss,
        n,
        rhoMinus,
        rhoUMinus,
        EMinus,
        rhoBC,
        rhoUBC,
        EBC
    );

    // Correct EBC
    EBC = 0.5*(EBC + EMinus);
}
