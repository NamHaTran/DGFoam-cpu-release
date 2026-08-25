void dgCompressibleSymmetryBoundaryField::updateConservativeGhostState
(
    const label,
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
    rhoPlus  = rhoMinus;
    rhoUPlus = rhoUMinus - 2.0*(n & rhoUMinus)*n;
    EPlus    = EMinus;
}


void dgCompressibleSymmetryBoundaryField::updateConservativeBCValue
(
    const label,
    const label,
    const label,
    const vector& n,
    const scalar rhoMinus,
    const vector& rhoUMinus,
    const scalar EMinus,
    scalar& rhoBC,
    vector& rhoUBC,
    scalar& EBC
) const
{
    rhoBC  = rhoMinus;
    rhoUBC = rhoUMinus - (n & rhoUMinus)*n;
    EBC    = EMinus;
}
