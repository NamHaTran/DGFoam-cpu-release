#ifndef Foam_gpuEqnOfStateConfig_H
#define Foam_gpuEqnOfStateConfig_H
#include "label.H"
#include "gpuIdealGasConfig.H"
#include "gpuPengRobinsonConfig.H"
namespace Foam
{
struct dgDeviceEqnOfStateConfig
{
    label modelId;
    union { dgDeviceIdealGasParams idealGas; dgDevicePengRobinsonParams pengRobinson; } params;
};
}
#endif
