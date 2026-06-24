#ifndef Foam_gpuEqnOfStateConfig_H
#define Foam_gpuEqnOfStateConfig_H
#include "label.H"
#include "../../equationOfState/idealGas/gpuIdealGasConfig.H"
#include "../../equationOfState/pengRobinson/gpuPengRobinsonConfig.H"
namespace Foam
{
struct dgDeviceEqnOfStateConfig
{
    label modelId;
    union { dgDeviceIdealGasParams idealGas; dgDevicePengRobinsonParams pengRobinson; } params;
};
}
#endif
