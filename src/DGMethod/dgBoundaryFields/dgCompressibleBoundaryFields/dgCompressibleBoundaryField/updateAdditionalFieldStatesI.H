/*---------------------------------------------------------------------------*\
  Additional conservative ghost and physical-middle state application.
\*---------------------------------------------------------------------------*/

template<class Type>
inline void Foam::dgCompressibleBoundaryField::updateAdditionalFieldBCValue
(
    const word& fieldName,
    const label cellID,
    const label faceLocalID,
    const label localGauss,
    const vector& n,
    const Type& minus,
    Type& mid
) const
{
    // Existing derived BCs provide both traces through the ghost-state hook.
    // A temporary ghost value preserves that dispatch while extracting only
    // the physical-middle state here.
    Type plus;
    updateAdditionalFieldGhostState
    (
        fieldName, cellID, faceLocalID, localGauss, n, minus, plus, mid
    );
}


template<class Type>
inline void Foam::dgCompressibleBoundaryField::updateAdditionalFieldStates
(
    const word& fieldName,
    const label cellID,
    const label faceLocalID,
    const label localGauss,
    const vector& n,
    const Type& minus,
    Type& plus,
    Type& mid
) const
{
    updateAdditionalFieldGhostState
    (
        fieldName, cellID, faceLocalID, localGauss, n, minus, plus, mid
    );

    updateAdditionalFieldBCValue
    (
        fieldName, cellID, faceLocalID, localGauss, n, minus, mid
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
