#ifndef Foam_gpuTransportConfig_H
#define Foam_gpuTransportConfig_H
#include "label.H"
#include "gpuSutherlandConfig.H"
#include "gpuPowerVHSConfig.H"
namespace Foam
{
struct dgDeviceTransportConfig
{
    label modelId;
    union { dgDeviceSutherlandParams Sutherland; dgDevicePowerVHSParams powerVHS; } params;
};
}
#endif
