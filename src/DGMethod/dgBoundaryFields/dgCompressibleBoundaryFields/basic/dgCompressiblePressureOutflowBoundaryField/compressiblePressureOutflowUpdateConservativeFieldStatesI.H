void dgCompressiblePressureOutflowBoundaryField::evaluateState
(
    const BoundaryPoint& point,
    const ConservativeState& minus,
    BoundaryStates& states
) const
{
    const scalar rhoMinusSafe = max(minus.rho, scalar(SMALL));
    const vector UMinus = minus.rhoU/rhoMinusSafe;
    const scalar kMinus = 0.5*magSqr(UMinus);
    const scalar heMinus = minus.E/rhoMinusSafe - kMinus;
    const scalar aMinus =
        max(thermo_.calcSpeedOfSoundFromRhoHe(point.cellID, rhoMinusSafe, heMinus), scalar(SMALL));
    const scalar machMinus = mag(point.n & UMinus)/aMinus;

    if (machMinus >= subsonicMachThreshold_)
    {
        states.plus = minus;
        states.mid = minus;
        return;
    }

    states.plus.rho = minus.rho;
    states.plus.rhoU = minus.rhoU;
    const scalar pMinus =
        thermo_.calcPressureFromRhoHe(point.cellID, rhoMinusSafe, heMinus);
    const scalar pPlus =
        (2*pValue_ - pMinus <= 0) ? pValue_ : (2*pValue_ - pMinus);
    states.plus.E = pressureVelocityToConservativeEnergy
    (
        pPlus,
        rhoMinusSafe,
        UMinus
    );
    states.mid.rho = states.plus.rho;
    states.mid.rhoU = states.plus.rhoU;
    states.mid.E = 0.5*(states.plus.E + minus.E);
}
