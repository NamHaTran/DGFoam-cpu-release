#ifndef Foam_timeSchemeIds_H
#define Foam_timeSchemeIds_H

#include "label.H"

// Stable IDs used to dispatch runtime-selected time schemes on the GPU.
// Keep existing values unchanged when adding a new scheme.
#define FOAM_TIME_SCHEME_IDS(Model) \
    Model(Euler, 1)                 \
    Model(RK4, 2)                   \
    Model(SSPRK2, 3)                \
    Model(SSPRK3, 4)                \
    Model(SSPRK4, 5)

namespace Foam
{
namespace timeSchemeIds
{

#define FOAM_DECLARE_TIME_SCHEME_ID(Name, Id) Name = Id,

enum class timeScheme : label
{
    dgTimeSchemeBase = 0,
    FOAM_TIME_SCHEME_IDS(FOAM_DECLARE_TIME_SCHEME_ID)
};

#undef FOAM_DECLARE_TIME_SCHEME_ID

template<class SchemeId>
constexpr label toLabel(const SchemeId id)
{
    return static_cast<label>(id);
}

namespace detail
{
#define FOAM_TIME_SCHEME_ID_CASE(Name, Id) case Id: break;

// Duplicate IDs (including the reserved base ID 0) fail at compile time.
inline void checkTimeSchemeIds(const label id)
{
    switch (id)
    {
        case 0: break;
        FOAM_TIME_SCHEME_IDS(FOAM_TIME_SCHEME_ID_CASE)
        default: break;
    }
}

#undef FOAM_TIME_SCHEME_ID_CASE
} // End namespace detail

#define FOAM_CONCRETE_TIME_SCHEME_ID_CASE(Name, Id) case Id: return true;

inline bool isConcreteTimeSchemeId(const label id)
{
    switch (id)
    {
        FOAM_TIME_SCHEME_IDS(FOAM_CONCRETE_TIME_SCHEME_ID_CASE)
        default: return false;
    }
}

#undef FOAM_CONCRETE_TIME_SCHEME_ID_CASE

} // End namespace timeSchemeIds
} // End namespace Foam

#endif
