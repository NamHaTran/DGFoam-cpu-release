#ifndef Foam_gpuRhoBasedConservativeConfig_H
#define Foam_gpuRhoBasedConservativeConfig_H
#include "label.H"
#include "scalar.H"
namespace Foam 
{ 
    struct dgDeviceRhoBasedConservativeParams
    { 
        label selfDiffusion; 
        scalar selfDiffCoeffScale; 
    };
}
#endif
