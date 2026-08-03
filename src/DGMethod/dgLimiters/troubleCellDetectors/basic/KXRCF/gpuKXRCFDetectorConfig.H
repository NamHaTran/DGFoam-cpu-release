#ifndef Foam_gpuKXRCFDetectorConfig_H
#define Foam_gpuKXRCFDetectorConfig_H

#include "scalar.H"
#include "label.H"

namespace Foam
{

struct dgDeviceKXRCFDetectorParams
{
    label directionFieldSlot;
    bool LPRMode;
    bool includeBoundaryFaces;
    scalar threshold;
};

} // End namespace Foam

#endif
