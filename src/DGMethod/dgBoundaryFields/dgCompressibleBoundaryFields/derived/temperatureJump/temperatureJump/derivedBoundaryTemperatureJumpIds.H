/*---------------------------------------------------------------------------*\
  Copyright (C) 2024-2026 Ha Nam Tran
-------------------------------------------------------------------------------
License
    This file is part of DGFoam.
\*---------------------------------------------------------------------------*/

#ifndef Foam_derivedBoundaryTemperatureJumpIds_H
#define Foam_derivedBoundaryTemperatureJumpIds_H

#include "label.H"

#define FOAM_DG_TEMPERATURE_JUMP_MODEL_IDS(Model) \
    Model(Smoluchowski, 1)

namespace Foam
{
namespace derivedBoundaryTemperatureJumpIds
{

#define FOAM_DECLARE_TEMPERATURE_JUMP_ID(Name, Id) Name = Id,

enum class temperatureJumpModel : label
{
    temperatureJumpBase = 0,
    FOAM_DG_TEMPERATURE_JUMP_MODEL_IDS(FOAM_DECLARE_TEMPERATURE_JUMP_ID)
};

#undef FOAM_DECLARE_TEMPERATURE_JUMP_ID

template<class ModelId>
constexpr label toLabel(const ModelId id)
{
    return static_cast<label>(id);
}

#define FOAM_CONCRETE_TEMPERATURE_JUMP_ID_CASE(Name, Id) case Id: return true;

inline bool isConcreteTemperatureJumpModelId(const label id)
{
    switch (id)
    {
        FOAM_DG_TEMPERATURE_JUMP_MODEL_IDS
        (
            FOAM_CONCRETE_TEMPERATURE_JUMP_ID_CASE
        )
        default: return false;
    }
}

#undef FOAM_CONCRETE_TEMPERATURE_JUMP_ID_CASE

} // End namespace derivedBoundaryTemperatureJumpIds
} // End namespace Foam

#endif

// ************************************************************************* //
