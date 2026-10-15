/*---------------------------------------------------------------------------*\
  Primitive-gradient ghost and physical-middle state application.
\*---------------------------------------------------------------------------*/

template<class GradUType>
inline void Foam::dgCompressibleBoundaryField::updatePrimitiveGradFieldStates
(
    const BoundaryPoint& point,
    const GradientInput<GradUType>& minus,
    GradientOutput<GradUType> plus,
    GradientOutput<GradUType> mid
) const
{
    evaluateGradientGhost(point, minus, plus);
    evaluateGradientMid(point, minus, mid);
}
