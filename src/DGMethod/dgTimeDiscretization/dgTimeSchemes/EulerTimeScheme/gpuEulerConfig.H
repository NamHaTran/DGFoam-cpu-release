#ifndef Foam_gpuEulerConfig_H
#define Foam_gpuEulerConfig_H

#include "gpuTimeStageConfig.H"

namespace Foam
{
struct dgDeviceEulerTimeSchemeParams
{
    static constexpr label nStages = 1;
    static constexpr label nStateSlots = 1;
    static constexpr label nResidualSlots = 1;
    dgDeviceTimeStageConfig stages[nStages];
};
}
#endif
