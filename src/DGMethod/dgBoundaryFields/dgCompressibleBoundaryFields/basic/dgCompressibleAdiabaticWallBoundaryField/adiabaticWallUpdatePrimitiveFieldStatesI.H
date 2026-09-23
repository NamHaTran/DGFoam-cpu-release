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
void dgCompressibleAdiabaticWallBoundaryField::updatePrimitiveGradientGhostState \
( \
    const label, const label, const label, const vector& n, \
    const vector& gradRhoMinus, const Type& gradUMinus, \
    const vector& gradTMinus, const vector& gradPMinus, \
    vector& gradRhoPlus, Type& gradUPlus, vector& gradTPlus, vector& gradPPlus \
) const \
{ \
    assignAdiabaticWallPrimitiveGradient \
    ( \
        n, gradRhoMinus, gradUMinus, gradTMinus, gradPMinus, \
        gradRhoPlus, gradUPlus, gradTPlus, gradPPlus, true \
    ); \
} \
void dgCompressibleAdiabaticWallBoundaryField::updatePrimitiveGradientBCValue \
( \
    const label, const label, const label, const vector& n, \
    const vector& gradRhoMinus, const Type& gradUMinus, \
    const vector& gradTMinus, const vector& gradPMinus, \
    vector& gradRhoBC, Type& gradUBC, vector& gradTBC, vector& gradPBC \
) const \
{ \
    assignAdiabaticWallPrimitiveGradient \
    ( \
        n, gradRhoMinus, gradUMinus, gradTMinus, gradPMinus, \
        gradRhoBC, gradUBC, gradTBC, gradPBC, false \
    ); \
}

FOAM_ADIABATIC_WALL_PRIMITIVE_GRADIENT_STATE(tensor)
FOAM_ADIABATIC_WALL_PRIMITIVE_GRADIENT_STATE(symmTensor)
FOAM_ADIABATIC_WALL_PRIMITIVE_GRADIENT_STATE(sphericalTensor)

#undef FOAM_ADIABATIC_WALL_PRIMITIVE_GRADIENT_STATE
