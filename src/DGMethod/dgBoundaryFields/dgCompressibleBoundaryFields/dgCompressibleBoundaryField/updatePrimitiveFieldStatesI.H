/*---------------------------------------------------------------------------*\
  Primitive-gradient ghost and physical-middle state application.
\*---------------------------------------------------------------------------*/

template<class GradUType>
inline void Foam::dgCompressibleBoundaryField::updatePrimitiveGradFieldStates
(
    const label cellID,
    const label faceLocalID,
    const label localGauss,
    const vector& n,
    const vector& gradRhoMinus,
    const GradUType& gradUMinus,
    const vector& gradTMinus,
    const vector& gradPMinus,
    vector& gradRhoPlus,
    GradUType& gradUPlus,
    vector& gradTPlus,
    vector& gradPPlus,
    vector& gradRhoBC,
    GradUType& gradUBC,
    vector& gradTBC,
    vector& gradPBC
) const
{
    updatePrimitiveGradFieldGhostState
    (
        cellID, faceLocalID, localGauss, n,
        gradRhoMinus, gradUMinus, gradTMinus, gradPMinus,
        gradRhoPlus, gradUPlus, gradTPlus, gradPPlus
    );

    updatePrimitiveGradFieldBCValue
    (
        cellID, faceLocalID, localGauss, n,
        gradRhoMinus, gradUMinus, gradTMinus, gradPMinus,
        gradRhoBC, gradUBC, gradTBC, gradPBC
    );
}


template<class GradUType>
inline void Foam::dgCompressibleBoundaryField::updatePrimitiveGradFieldGhostState
(
    const label cellID,
    const label faceLocalID,
    const label localGauss,
    const vector& n,
    const vector& gradRhoMinus,
    const GradUType& gradUMinus,
    const vector& gradTMinus,
    const vector& gradPMinus,
    vector& gradRhoPlus,
    GradUType& gradUPlus,
    vector& gradTPlus,
    vector& gradPPlus
) const
{
    updatePrimitiveGradientGhostState
    (
        cellID, faceLocalID, localGauss, n,
        gradRhoMinus, gradUMinus, gradTMinus, gradPMinus,
        gradRhoPlus, gradUPlus, gradTPlus, gradPPlus
    );
}


template<class GradUType>
inline void Foam::dgCompressibleBoundaryField::updatePrimitiveGradFieldBCValue
(
    const label cellID,
    const label faceLocalID,
    const label localGauss,
    const vector& n,
    const vector& gradRhoMinus,
    const GradUType& gradUMinus,
    const vector& gradTMinus,
    const vector& gradPMinus,
    vector& gradRhoBC,
    GradUType& gradUBC,
    vector& gradTBC,
    vector& gradPBC
) const
{
    updatePrimitiveGradientBCValue
    (
        cellID, faceLocalID, localGauss, n,
        gradRhoMinus, gradUMinus, gradTMinus, gradPMinus,
        gradRhoBC, gradUBC, gradTBC, gradPBC
    );
}
