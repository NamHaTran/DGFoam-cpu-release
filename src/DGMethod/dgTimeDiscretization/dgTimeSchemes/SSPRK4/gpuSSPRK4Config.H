#ifndef Foam_gpuSSPRK4Config_H
#define Foam_gpuSSPRK4Config_H

#include "gpuTimeStageConfig.H"

namespace Foam
{
struct dgDeviceSSPRK4TimeSchemeParams
{
    static constexpr label nStages = 5;
    static constexpr label nStateSlots = 5;
    static constexpr label nResidualSlots = 2;
    dgDeviceTimeStageConfig stages[nStages];
};
}
#endif
