namespace
{
template<class GradUType>
void assignAdiabaticWallPrimitiveGradient
(
    const vector& n,
    const vector& gradRhoMinus,
    const GradUType& gradUMinus,
    const vector& gradTMinus,
    const vector& gradPMinus,
    vector& gradRho,
    GradUType& gradU,
    vector& gradT,
    vector& gradP,
    const bool ghost
)
{
    gradRho =
        gradRhoMinus
      - (ghost ? scalar(2) : scalar(1))*(n & gradRhoMinus)*n;
    gradU = gradUMinus;
    gradP = gradPMinus;
    gradT = gradTMinus - (ghost ? scalar(2) : scalar(1))*(n & gradTMinus)*n;
}
}

#define FOAM_ADIABATIC_WALL_PRIMITIVE_GRADIENT_STATE(Type) \
void dgCompressibleAdiabaticWallBoundaryField::evaluateGradientGhost \
( \
    const BoundaryPoint& point, \
    const GradientInput<Type>& minus, \
    GradientOutput<Type>& plus \
) const \
{ \
    assignAdiabaticWallPrimitiveGradient \
    ( \
        point.n, minus.rho, minus.U, minus.T, minus.p, \
        plus.rho, plus.U, plus.T, plus.p, true \
    ); \
} \
void dgCompressibleAdiabaticWallBoundaryField::evaluateGradientMid \
( \
    const BoundaryPoint& point, \
    const GradientInput<Type>& minus, \
    GradientOutput<Type>& mid \
) const \
{ \
    assignAdiabaticWallPrimitiveGradient \
    ( \
        point.n, minus.rho, minus.U, minus.T, minus.p, \
        mid.rho, mid.U, mid.T, mid.p, false \
    ); \
}

FOAM_ADIABATIC_WALL_PRIMITIVE_GRADIENT_STATE(tensor)
FOAM_ADIABATIC_WALL_PRIMITIVE_GRADIENT_STATE(symmTensor)
FOAM_ADIABATIC_WALL_PRIMITIVE_GRADIENT_STATE(sphericalTensor)

#undef FOAM_ADIABATIC_WALL_PRIMITIVE_GRADIENT_STATE
