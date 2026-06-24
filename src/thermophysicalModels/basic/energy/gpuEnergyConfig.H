#ifndef Foam_gpuEnergyConfig_H
#define Foam_gpuEnergyConfig_H

#include "label.H"
#include "../../energyModels/sensibleInternalEnergy/gpuSensibleInternalEnergyConfig.H"
namespace Foam
{
struct dgDeviceEnergyConfig
{
    label modelId;
    union { dgDeviceSensibleInternalEnergyParams sensibleInternalEnergy; } params;
};
}
#endif
