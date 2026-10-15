void dgCompressibleAdiabaticWallBoundaryField::evaluateState
(
    const BoundaryPoint&,
    const ConservativeState& minus,
    BoundaryStates& states
) const
{
    states.plus.rho = minus.rho;
    states.plus.rhoU = -minus.rhoU;
    states.plus.E = minus.E;
    states.mid.rho = minus.rho;
    states.mid.rhoU = vector::zero;
    states.mid.E = minus.E;
}
