#ifndef Foam_gpuSSPRK3Config_H
#define Foam_gpuSSPRK3Config_H

#include "gpuTimeStageConfig.H"

namespace Foam
{
struct dgDeviceSSPRK3TimeSchemeParams
{
    static constexpr label nStages = 3;
    static constexpr label nStateSlots = 1;
    static constexpr label nResidualSlots = 1;
    dgDeviceTimeStageConfig stages[nStages];
};
}
#endif
