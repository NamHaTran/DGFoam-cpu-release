#ifndef Foam_gpuThermoConservativeConfig_H
#define Foam_gpuThermoConservativeConfig_H
#include "label.H"
#include "gpuRhoBasedConservativeConfig.H"
namespace Foam
{
struct dgDeviceThermoConservativeConfig
{
    label modelId;
    union 
    { 
        dgDeviceRhoBasedConservativeParams rhoBasedConservative; 
    } params;
};
}
#endif
