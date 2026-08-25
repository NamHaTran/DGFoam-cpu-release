void dgCompressiblePressureMachTemperatureBoundaryField::updateConservativeGhostState
(
    const label,
    const label,
    const label,
    const vector&,
    const scalar,
    const vector&,
    const scalar,
    scalar& rhoPlus,
    vector& rhoUPlus,
    scalar& EPlus
) const
{
    rhoPlus  = rhoValue_;
    rhoUPlus = rhoUValue_;
    EPlus    = EValue_;
}


void dgCompressiblePressureMachTemperatureBoundaryField::updateConservativeBCValue
(
    const label,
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
    rhoBC  = rhoValue_;
    rhoUBC = rhoUValue_;
    EBC    = EValue_;
}
