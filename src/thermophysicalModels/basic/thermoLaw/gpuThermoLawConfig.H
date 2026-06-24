#ifndef Foam_gpuThermoLawConfig_H
#define Foam_gpuThermoLawConfig_H
#include "label.H"
#include "../../thermoModels/constantCp/gpuConstantCpConfig.H"
namespace Foam
{
struct dgDeviceThermoLawConfig
{
    label modelId;
    union { dgDeviceConstantCpParams constantCp; } params;
};
}
#endif
