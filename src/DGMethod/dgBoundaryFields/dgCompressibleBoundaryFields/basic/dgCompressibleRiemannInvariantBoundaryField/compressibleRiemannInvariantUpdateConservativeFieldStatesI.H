void dgCompressibleRiemannInvariantBoundaryField::evaluateState
(
    const BoundaryPoint& point,
    const ConservativeState& minus,
    BoundaryStates& states
) const
{
    const scalar gammaMinusOne = gammaInf_ - 1.0;
    const scalar gammaInv = 1.0/gammaInf_;
    const scalar gammaMinusOneInv = 1.0/gammaMinusOne;
    const vector UMinus = minus.rhoU/minus.rho;
    const scalar VnMinus = point.n & UMinus;
    const scalar VnInf = point.n & UInf_;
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
            states.plus = minus;
            states.mid = minus;
            return;
        }
    }

    const scalar kMinus = 0.5*magSqr(UMinus);
    const scalar heMinus = minus.E/minus.rho - kMinus;
    const scalar pMinus = thermo_.calcPressureFromRhoHe(point.cellID, minus.rho, heMinus);
    const scalar cMinusLocal = sqrt(gammaInf_*pMinus/minus.rho);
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
        UBC = UInf_ + (VnBC - VnInf)*point.n;
        sBC = sInf_;
    }
    else
    {
        UBC = UMinus + (VnBC - VnMinus)*point.n;
        sBC = pMinus/pow(minus.rho, gammaInf_);
    }

    states.plus.rho = pow((cBC*cBC)/(gammaInf_*sBC), gammaMinusOneInv);
    const scalar pBC = states.plus.rho*cBC*cBC*gammaInv;
    states.plus.rhoU = states.plus.rho*UBC;

    if (thermo_.heIsInternalEnergy())
    {
        states.plus.E = pBC*gammaMinusOneInv + 0.5*states.plus.rho*magSqr(UBC);
    }
    else
    {
        states.plus.E = pBC*gammaMinusOneInv + 0.5*states.plus.rho*magSqr(UBC) - pBC;
    }
    states.mid.rho = 0.5*(minus.rho + states.plus.rho);
    states.mid.rhoU = 0.5*(minus.rhoU + states.plus.rhoU);
    states.mid.E = 0.5*(minus.E + states.plus.E);
}
