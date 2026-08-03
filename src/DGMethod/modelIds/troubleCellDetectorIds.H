/*---------------------------------------------------------------------------*\
  Copyright (C) 2024-2026 Ha Nam Tran
-------------------------------------------------------------------------------
License
    This file is part of DGFoam.
\*---------------------------------------------------------------------------*/

#ifndef Foam_troubleCellDetectorIds_H
#define Foam_troubleCellDetectorIds_H

#include "label.H"

#define FOAM_DG_TROUBLE_CELL_DETECTOR_IDS(Model) \
    Model(TVBMinmod, 1)                          \
    Model(PerssonPeraire, 2)                     \
    Model(KXRCF, 3)

namespace Foam
{
namespace troubleCellDetectorIds
{

#define FOAM_DECLARE_TROUBLE_CELL_DETECTOR_ID(Name, Id) Name = Id,

enum class detector : label
{
    none = 0,
    FOAM_DG_TROUBLE_CELL_DETECTOR_IDS(FOAM_DECLARE_TROUBLE_CELL_DETECTOR_ID)
};

#undef FOAM_DECLARE_TROUBLE_CELL_DETECTOR_ID

template<class DetectorId>
constexpr label toLabel(const DetectorId id)
{
    return static_cast<label>(id);
}

#define FOAM_CONCRETE_TROUBLE_CELL_DETECTOR_ID_CASE(Name, Id) case Id: return true;

inline bool isConcreteDetectorId(const label id)
{
    switch (id)
    {
        FOAM_DG_TROUBLE_CELL_DETECTOR_IDS(FOAM_CONCRETE_TROUBLE_CELL_DETECTOR_ID_CASE)
        default: return false;
    }
}

#undef FOAM_CONCRETE_TROUBLE_CELL_DETECTOR_ID_CASE

} // End namespace troubleCellDetectorIds
} // End namespace Foam

#endif

// ************************************************************************* //
