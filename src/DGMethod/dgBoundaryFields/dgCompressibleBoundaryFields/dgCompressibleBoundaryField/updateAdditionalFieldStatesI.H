/*---------------------------------------------------------------------------*\
  Additional conservative ghost and physical-middle state application.
\*---------------------------------------------------------------------------*/

template<class Type>
inline void Foam::dgCompressibleBoundaryField::updateAdditionalFieldStates
(
    const BoundaryPoint& point,
    const word& fieldName,
    const Type& minus,
    TracePair<Type> traces
) const
{
    evaluateAdditional(point, fieldName, minus, traces);

    // Preserve the existing second evaluation for the physical trace.
    Type temporaryPlus;
    evaluateAdditional
    (
        point, fieldName, minus, TracePair<Type>{temporaryPlus, traces.mid}
    );
}


template<class Type>
inline void Foam::dgCompressibleBoundaryField::updateAdditionalGradFieldGhostState
(
    const vector& n,
    const Type& minus,
    Type& plus
) const
{
    updateAdditionalGradientGhostState(n, minus, plus);
}


template<class Type>
inline void Foam::dgCompressibleBoundaryField::updateAdditionalGradFieldBCValue
(
    const vector& n,
    const Type& minus,
    Type& BCValue
) const
{
    updateAdditionalGradientBCValue(n, minus, BCValue);
}


template<class Type>
inline void Foam::dgCompressibleBoundaryField::updateAdditionalGradFieldStates
(
    const vector& n,
    const Type& minus,
    Type& plus,
    Type& BCValue
) const
{
    updateAdditionalGradFieldGhostState(n, minus, plus);
    updateAdditionalGradFieldBCValue(n, minus, BCValue);
}
