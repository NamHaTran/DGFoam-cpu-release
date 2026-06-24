#ifndef Foam_gpuTransportConfig_H
#define Foam_gpuTransportConfig_H
#include "label.H"
#include "../../transportModels/Sutherland/gpuSutherlandConfig.H"
#include "../../transportModels/powerVHS/gpuPowerVHSConfig.H"
namespace Foam
{
struct dgDeviceTransportConfig
{
    label modelId;
    union { dgDeviceSutherlandParams Sutherland; dgDevicePowerVHSParams powerVHS; } params;
};
}
#endif
