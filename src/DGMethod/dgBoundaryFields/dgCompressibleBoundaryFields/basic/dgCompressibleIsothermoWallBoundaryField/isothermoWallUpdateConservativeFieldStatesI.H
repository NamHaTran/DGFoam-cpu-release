void dgCompressibleIsothermoWallBoundaryField::evaluateState
(
    const BoundaryPoint&,
    const ConservativeState& minus,
    BoundaryStates& states
) const
{
    states.plus = dgBoundaryHelper::reflectWallVelocity(minus, UWall_);
    states.mid = dgBoundaryHelper::fromRhoTU(thermo_, minus.rho, TWall_, UWall_);
}
