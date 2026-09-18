void dgCompressiblePressureMachTemperatureBoundaryField::updateConservativeFieldStates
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
    scalar& EPlus,
    scalar& rhoBC,
    vector& rhoUBC,
    scalar& EBC
) const
{
    rhoPlus = rhoValue_;
    rhoUPlus = rhoUValue_;
    EPlus = EValue_;
    rhoBC = rhoPlus;
    rhoUBC = rhoUPlus;
    EBC = EPlus;
}
