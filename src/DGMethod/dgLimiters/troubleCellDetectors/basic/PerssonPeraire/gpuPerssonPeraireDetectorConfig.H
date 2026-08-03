#ifndef Foam_gpuPerssonPeraireDetectorConfig_H
#define Foam_gpuPerssonPeraireDetectorConfig_H

#include "scalar.H"

namespace Foam
{

struct dgDevicePerssonPeraireDetectorParams
{
    scalar s0;
    scalar kappa;
};

} // End namespace Foam

#endif
