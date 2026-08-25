namespace
{
inline scalar symmetryAdditionalPlus
(
    const scalar minus,
    const vector&
)
{
    return minus;
}

inline vector symmetryAdditionalPlus
(
    const vector& minus,
    const vector& n
)
{
    return minus - 2.0*(n & minus)*n;
}

inline tensor symmetryAdditionalPlus
(
    const tensor& minus,
    const vector& n
)
{
    const tensor reflection(tensor::I - 2.0*sqr(n));
    return reflection & minus & reflection;
}

template<class Type>
void assignSymmetryAdditionalField
(
    const vector& n,
    const Type& minus,
    Type& plus,
    Type& mid
)
{
    plus = symmetryAdditionalPlus(minus, n);
    mid = scalar(0.5)*(minus + plus);
}
}


void dgCompressibleSymmetryBoundaryField::updateAdditionalFieldGhostState
(
    const word&,
    const label,
    const label,
    const label,
    const vector& n,
    const scalar& minus,
    scalar& plus,
    scalar& mid
) const
{
    assignSymmetryAdditionalField(n, minus, plus, mid);
}


void dgCompressibleSymmetryBoundaryField::updateAdditionalGradientGhostState
(
    const vector& n,
    const vector& minus,
    vector& plus
) const
{
    plus = minus - 2.0*(n & minus)*n;
}


void dgCompressibleSymmetryBoundaryField::updateAdditionalGradientGhostState
(
    const vector& n,
    const tensor& minus,
    tensor& plus
) const
{
    const tensor reflection(tensor::I - 2.0*sqr(n));
    plus = reflection & minus & reflection;
}


void dgCompressibleSymmetryBoundaryField::updateAdditionalGradientBCValue
(
    const vector& n,
    const vector& minus,
    vector& BCValue
) const
{
    BCValue = minus - (n & minus)*n;
}


void dgCompressibleSymmetryBoundaryField::updateAdditionalGradientBCValue
(
    const vector& n,
    const tensor& minus,
    tensor& BCValue
) const
{
    const tensor projection(tensor::I - sqr(n));
    BCValue = projection & minus & projection;
}


void dgCompressibleSymmetryBoundaryField::updateAdditionalFieldGhostState
(
    const word&,
    const label,
    const label,
    const label,
    const vector& n,
    const vector& minus,
    vector& plus,
    vector& mid
) const
{
    assignSymmetryAdditionalField(n, minus, plus, mid);
}


void dgCompressibleSymmetryBoundaryField::updateAdditionalFieldGhostState
(
    const word&,
    const label,
    const label,
    const label,
    const vector& n,
    const tensor& minus,
    tensor& plus,
    tensor& mid
) const
{
    assignSymmetryAdditionalField(n, minus, plus, mid);
}
