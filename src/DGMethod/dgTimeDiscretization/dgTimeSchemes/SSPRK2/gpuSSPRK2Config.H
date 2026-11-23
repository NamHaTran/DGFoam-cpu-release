#ifndef Foam_gpuSSPRK2Config_H
#define Foam_gpuSSPRK2Config_H

#include "gpuTimeStageConfig.H"

namespace Foam
{
struct dgDeviceSSPRK2TimeSchemeParams
{
    static constexpr label nStages = 2;
    static constexpr label nStateSlots = 1;
    static constexpr label nResidualSlots = 1;
    dgDeviceTimeStageConfig stages[nStages];
};
}
#endif
