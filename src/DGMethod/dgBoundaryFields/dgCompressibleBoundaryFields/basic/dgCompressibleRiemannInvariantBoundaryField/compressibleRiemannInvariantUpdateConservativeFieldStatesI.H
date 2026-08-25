void dgCompressibleRiemannInvariantBoundaryField::updateConservativeGhostState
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
    const scalar gammaMinusOne = gammaInf_ - 1.0;
    const scalar gammaInv = 1.0/gammaInf_;
    const scalar gammaMinusOneInv = 1.0/gammaMinusOne;
    const vector UMinus = rhoUMinus/rhoMinus;
    const scalar VnMinus = n & UMinus;
    const scalar VnInf = n & UInf_;
    const scalar magUMinus = mag(UMinus);

    if
    (
        fallbackToZeroGradientIfTangential_
     && magUMinus > tangentialMinSpeed_
    )
    {
        const scalar cosTheta = min(mag(VnMinus)/magUMinus, scalar(1));
        const scalar tangentialCosTol =
            Foam::sin(degToRad(tangentialAngleTolDeg_));

        if (cosTheta <= tangentialCosTol)
        {
            rhoPlus = rhoMinus;
            rhoUPlus = rhoUMinus;
            EPlus = EMinus;
            return;
        }
    }

    const scalar kMinus = 0.5*magSqr(UMinus);
    const scalar heMinus = EMinus/rhoMinus - kMinus;
    const scalar pMinus = thermo_.calcPressureFromRhoHe(cellID, rhoMinus, heMinus);
    const scalar cMinusLocal = sqrt(gammaInf_*pMinus/rhoMinus);
    const scalar machMinus = mag(VnMinus)/max(cMinusLocal, SMALL);
    scalar rPlus = Zero;
    scalar rMinus = Zero;

    if (VnMinus <= 0.0)
    {
        if (machMinus < 1.0)
        {
            rPlus = VnMinus + 2.0*cMinusLocal*gammaMinusOneInv;
            rMinus = VnInf - 2.0*cInf_*gammaMinusOneInv;
        }
        else
        {
            rPlus = VnInf + 2.0*cInf_*gammaMinusOneInv;
            rMinus = VnInf - 2.0*cInf_*gammaMinusOneInv;
        }
    }
    else
    {
        if (machMinus < 1.0)
        {
            rPlus = VnMinus + 2.0*cMinusLocal*gammaMinusOneInv;
            rMinus = VnInf - 2.0*cInf_*gammaMinusOneInv;
        }
        else
        {
            rPlus = VnMinus + 2.0*cMinusLocal*gammaMinusOneInv;
            rMinus = VnMinus - 2.0*cMinusLocal*gammaMinusOneInv;
        }
    }

    const scalar VnBC = 0.5*(rPlus + rMinus);
    const scalar cBC = 0.25*gammaMinusOne*(rPlus - rMinus);
    vector UBC(Zero);
    scalar sBC = Zero;

    if (VnMinus <= 0.0)
    {
        UBC = UInf_ + (VnBC - VnInf)*n;
        sBC = sInf_;
    }
    else
    {
        UBC = UMinus + (VnBC - VnMinus)*n;
        sBC = pMinus/pow(rhoMinus, gammaInf_);
    }

    rhoPlus = pow((cBC*cBC)/(gammaInf_*sBC), gammaMinusOneInv);
    const scalar pBC = rhoPlus*cBC*cBC*gammaInv;
    rhoUPlus = rhoPlus*UBC;

    if (thermo_.heIsInternalEnergy())
    {
        EPlus = pBC*gammaMinusOneInv + 0.5*rhoPlus*magSqr(UBC);
    }
    else
    {
        EPlus = pBC*gammaMinusOneInv + 0.5*rhoPlus*magSqr(UBC) - pBC;
    }
}


void dgCompressibleRiemannInvariantBoundaryField::updateConservativeBCValue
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
        cellID, faceLocalID, localGauss, n, rhoMinus, rhoUMinus, EMinus,
        rhoBC, rhoUBC, EBC
    );
    rhoBC = 0.5*(rhoMinus + rhoBC);
    rhoUBC = 0.5*(rhoUMinus + rhoUBC);
    EBC = 0.5*(EMinus + EBC);
}
