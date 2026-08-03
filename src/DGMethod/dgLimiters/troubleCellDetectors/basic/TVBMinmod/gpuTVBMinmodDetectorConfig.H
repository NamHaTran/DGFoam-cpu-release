#ifndef Foam_gpuTVBMinmodDetectorConfig_H
#define Foam_gpuTVBMinmodDetectorConfig_H

#include "scalar.H"
#include "label.H"

namespace Foam
{

struct dgDeviceTVBMinmodDetectorParams
{
    scalar M;
    scalar tolerance;
    bool includeBoundaryFaces;
};

} // End namespace Foam

#endif
