#ifndef Foam_gpuTimeSchemeConfig_H
#define Foam_gpuTimeSchemeConfig_H

#include "gpuEulerConfig.H"
#include "gpuRK4Config.H"
#include "gpuSSPRK2Config.H"
#include "gpuSSPRK3Config.H"
#include "gpuSSPRK4Config.H"

#include <type_traits>

namespace Foam
{
struct dgDeviceTimeSchemeConfig
{
    label modelId;
    label nStages;
    label nStateSlots;
    label nResidualSlots;

    union
    {
        dgDeviceEulerTimeSchemeParams Euler;
        dgDeviceRK4TimeSchemeParams RK4;
        dgDeviceSSPRK2TimeSchemeParams SSPRK2;
        dgDeviceSSPRK3TimeSchemeParams SSPRK3;
        dgDeviceSSPRK4TimeSchemeParams SSPRK4;
    } params;
};

static_assert
(
    std::is_trivially_copyable<dgDeviceTimeSchemeConfig>::value,
    "dgDeviceTimeSchemeConfig must remain directly copyable to device memory"
);
}
#endif
