#ifndef Foam_gpuRK4Config_H
#define Foam_gpuRK4Config_H

#include "gpuTimeStageConfig.H"

namespace Foam
{
struct dgDeviceRK4TimeSchemeParams
{
    static constexpr label nStages = 4;
    static constexpr label nStateSlots = 1;
    static constexpr label nResidualSlots = 4;
    dgDeviceTimeStageConfig stages[nStages];
};
}
#endif
