void dgCompressiblePressureMachTemperatureBoundaryField::evaluateState
(
    const BoundaryPoint&,
    const ConservativeState&,
    BoundaryStates& states
) const
{
    states.plus.rho = rhoValue_;
    states.plus.rhoU = rhoUValue_;
    states.plus.E = EValue_;
    states.mid = states.plus;
}
