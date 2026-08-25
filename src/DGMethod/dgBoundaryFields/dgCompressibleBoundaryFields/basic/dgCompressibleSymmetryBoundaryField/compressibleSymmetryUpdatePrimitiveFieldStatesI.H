namespace
{
inline tensor symmetryGradientGhostState(const tensor& value, const vector& n)
{
    const tensor reflection(tensor::I - 2.0*sqr(n));
    return reflection & value & reflection;
}

inline symmTensor symmetryGradientGhostState
(
    const symmTensor& value,
    const vector& n
)
{
    const tensor reflection(tensor::I - 2.0*sqr(n));
    return symm(reflection & tensor(value) & reflection);
}

inline sphericalTensor symmetryGradientGhostState
(
    const sphericalTensor& value,
    const vector&
)
{
    return value;
}

template<class GradUType>
void assignSymmetryPrimitiveGradientGhostState
(
    const vector& n,
    const vector& gradRhoMinus,
    const GradUType& gradUMinus,
    const vector& gradTMinus,
    const vector& gradPMinus,
    vector& gradRhoPlus,
    GradUType& gradUPlus,
    vector& gradTPlus,
    vector& gradPPlus
)
{
    gradRhoPlus = gradRhoMinus - 2.0*(n & gradRhoMinus)*n;
    gradUPlus = symmetryGradientGhostState(gradUMinus, n);
    gradTPlus = gradTMinus - 2.0*(n & gradTMinus)*n;
    gradPPlus = gradPMinus - 2.0*(n & gradPMinus)*n;
}

inline tensor symmetryGradientBCValue(const tensor& value, const vector& n)
{
    const tensor projection(tensor::I - sqr(n));
    return projection & value & projection;
}

inline symmTensor symmetryGradientBCValue
(
    const symmTensor& value,
    const vector& n
)
{
    const tensor projection(tensor::I - sqr(n));
    return symm(projection & tensor(value) & projection);
}

template<class GradUType>
void assignSymmetryPrimitiveGradientBCValue
(
    const vector& n,
    const vector& gradRhoMinus,
    const GradUType& gradUMinus,
    const vector& gradTMinus,
    const vector& gradPMinus,
    vector& gradRhoBC,
    GradUType& gradUBC,
    vector& gradTBC,
    vector& gradPBC
)
{
    gradRhoBC = gradRhoMinus - (n & gradRhoMinus)*n;
    gradUBC = symmetryGradientBCValue(gradUMinus, n);
    gradTBC = gradTMinus - (n & gradTMinus)*n;
    gradPBC = gradPMinus - (n & gradPMinus)*n;
}
}


void dgCompressibleSymmetryBoundaryField::updatePrimitiveGradientGhostState
(
    const label, const label, const label, const vector& n,
    const vector& gradRhoMinus, const tensor& gradUMinus,
    const vector& gradTMinus, const vector& gradPMinus,
    vector& gradRhoPlus, tensor& gradUPlus,
    vector& gradTPlus, vector& gradPPlus
) const
{
    assignSymmetryPrimitiveGradientGhostState
    (
        n, gradRhoMinus, gradUMinus, gradTMinus, gradPMinus,
        gradRhoPlus, gradUPlus, gradTPlus, gradPPlus
    );
}


void dgCompressibleSymmetryBoundaryField::updatePrimitiveGradientGhostState
(
    const label, const label, const label, const vector& n,
    const vector& gradRhoMinus, const symmTensor& gradUMinus,
    const vector& gradTMinus, const vector& gradPMinus,
    vector& gradRhoPlus, symmTensor& gradUPlus,
    vector& gradTPlus, vector& gradPPlus
) const
{
    assignSymmetryPrimitiveGradientGhostState
    (
        n, gradRhoMinus, gradUMinus, gradTMinus, gradPMinus,
        gradRhoPlus, gradUPlus, gradTPlus, gradPPlus
    );
}


void dgCompressibleSymmetryBoundaryField::updatePrimitiveGradientGhostState
(
    const label, const label, const label, const vector& n,
    const vector& gradRhoMinus, const sphericalTensor& gradUMinus,
    const vector& gradTMinus, const vector& gradPMinus,
    vector& gradRhoPlus, sphericalTensor& gradUPlus,
    vector& gradTPlus, vector& gradPPlus
) const
{
    assignSymmetryPrimitiveGradientGhostState
    (
        n, gradRhoMinus, gradUMinus, gradTMinus, gradPMinus,
        gradRhoPlus, gradUPlus, gradTPlus, gradPPlus
    );
}


void dgCompressibleSymmetryBoundaryField::updatePrimitiveGradientBCValue
(
    const label, const label, const label, const vector& n,
    const vector& gradRhoMinus, const tensor& gradUMinus,
    const vector& gradTMinus, const vector& gradPMinus,
    vector& gradRhoBC, tensor& gradUBC,
    vector& gradTBC, vector& gradPBC
) const
{
    assignSymmetryPrimitiveGradientBCValue
    (
        n, gradRhoMinus, gradUMinus, gradTMinus, gradPMinus,
        gradRhoBC, gradUBC, gradTBC, gradPBC
    );
}


void dgCompressibleSymmetryBoundaryField::updatePrimitiveGradientBCValue
(
    const label, const label, const label, const vector& n,
    const vector& gradRhoMinus, const symmTensor& gradUMinus,
    const vector& gradTMinus, const vector& gradPMinus,
    vector& gradRhoBC, symmTensor& gradUBC,
    vector& gradTBC, vector& gradPBC
) const
{
    assignSymmetryPrimitiveGradientBCValue
    (
        n, gradRhoMinus, gradUMinus, gradTMinus, gradPMinus,
        gradRhoBC, gradUBC, gradTBC, gradPBC
    );
}
