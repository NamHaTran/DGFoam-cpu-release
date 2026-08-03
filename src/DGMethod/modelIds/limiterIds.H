/*---------------------------------------------------------------------------*\
  Copyright (C) 2024-2026 Ha Nam Tran
-------------------------------------------------------------------------------
License
    This file is part of DGFoam.
\*---------------------------------------------------------------------------*/

#ifndef Foam_limiterIds_H
#define Foam_limiterIds_H

#include "label.H"

#define FOAM_DG_LIMITER_IDS(Model)             \
    Model(TVBLimiter, 1)                       \
    Model(positivityPreservingLimiter, 2)

namespace Foam
{
namespace limiterIds
{

#define FOAM_DECLARE_LIMITER_ID(Name, Id) Name = Id,

enum class limiter : label
{
    dgLimiterBase = 0,
    FOAM_DG_LIMITER_IDS(FOAM_DECLARE_LIMITER_ID)
};

#undef FOAM_DECLARE_LIMITER_ID

template<class LimiterId>
constexpr label toLabel(const LimiterId id)
{
    return static_cast<label>(id);
}

namespace detail
{

#define FOAM_LIMITER_ID_CASE(Name, Id) case Id: break;

inline void checkLimiterIds(const label id)
{
    switch (id)
    {
        case 0: break;
        FOAM_DG_LIMITER_IDS(FOAM_LIMITER_ID_CASE)
        default: break;
    }
}

#undef FOAM_LIMITER_ID_CASE

} // End namespace detail

#define FOAM_CONCRETE_LIMITER_ID_CASE(Name, Id) case Id: return true;

inline bool isConcreteLimiterId(const label id)
{
    switch (id)
    {
        FOAM_DG_LIMITER_IDS(FOAM_CONCRETE_LIMITER_ID_CASE)
        default: return false;
    }
}

#undef FOAM_CONCRETE_LIMITER_ID_CASE

} // End namespace limiterIds
} // End namespace Foam

#endif

// ************************************************************************* //
