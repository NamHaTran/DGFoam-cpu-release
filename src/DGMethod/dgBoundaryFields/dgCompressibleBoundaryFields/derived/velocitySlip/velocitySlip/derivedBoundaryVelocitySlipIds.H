/*---------------------------------------------------------------------------*\
  Copyright (C) 2024-2026 Ha Nam Tran
-------------------------------------------------------------------------------
License
    This file is part of DGFoam.
\*---------------------------------------------------------------------------*/

#ifndef Foam_derivedBoundaryVelocitySlipIds_H
#define Foam_derivedBoundaryVelocitySlipIds_H

#include "label.H"

#define FOAM_DG_VELOCITY_SLIP_MODEL_IDS(Model) \
    Model(Maxwell, 1)

namespace Foam
{
namespace derivedBoundaryVelocitySlipIds
{

#define FOAM_DECLARE_VELOCITY_SLIP_ID(Name, Id) Name = Id,

enum class velocitySlipModel : label
{
    velocitySlipBase = 0,
    FOAM_DG_VELOCITY_SLIP_MODEL_IDS(FOAM_DECLARE_VELOCITY_SLIP_ID)
};

#undef FOAM_DECLARE_VELOCITY_SLIP_ID

template<class ModelId>
constexpr label toLabel(const ModelId id)
{
    return static_cast<label>(id);
}

#define FOAM_CONCRETE_VELOCITY_SLIP_ID_CASE(Name, Id) case Id: return true;

inline bool isConcreteVelocitySlipModelId(const label id)
{
    switch (id)
    {
        FOAM_DG_VELOCITY_SLIP_MODEL_IDS
        (
            FOAM_CONCRETE_VELOCITY_SLIP_ID_CASE
        )
        default: return false;
    }
}

#undef FOAM_CONCRETE_VELOCITY_SLIP_ID_CASE

} // End namespace derivedBoundaryVelocitySlipIds
} // End namespace Foam

#endif

// ************************************************************************* //
