/*---------------------------------------------------------------------------*\
  Conservative ghost and physical-middle state application.
\*---------------------------------------------------------------------------*/

inline void Foam::dgCompressibleBoundaryField::updateConservativeFieldStates
(
    const label cellID,
    const label faceLocalID,
    const label localGauss,
    const vector& n,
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
    updateConservativeGhostState
    (
        cellID, faceLocalID, localGauss, n,
        rhoMinus, rhoUMinus, EMinus,
        rhoPlus, rhoUPlus, EPlus
    );

    updateConservativeBCValue
    (
        cellID, faceLocalID, localGauss, n,
        rhoMinus, rhoUMinus, EMinus,
        rhoBC, rhoUBC, EBC
    );
}

