#ifndef Foam_gpuTVBLimiterConfig_H
#define Foam_gpuTVBLimiterConfig_H

#include "label.H"
#include "scalar.H"

namespace Foam
{

struct dgDeviceTVBLimiterParams
{
    scalar M;
    scalar tolerance;
    label includeBoundaryFaces;
};

} // End namespace Foam

#endif
