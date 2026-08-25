#ifndef Foam_gpuDgCompressiblePressureOutflowBoundaryFieldConfig_H
#define Foam_gpuDgCompressiblePressureOutflowBoundaryFieldConfig_H
#include "scalar.H"
namespace Foam 
{ 
    struct dgDeviceCompressiblePressureOutflowBoundaryFieldParams
    { 
        scalar pValue; 
        scalar subsonicMachThreshold;
    };
}
#endif
