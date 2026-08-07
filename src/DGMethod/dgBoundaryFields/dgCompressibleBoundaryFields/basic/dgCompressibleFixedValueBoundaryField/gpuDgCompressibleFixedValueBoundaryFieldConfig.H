#ifndef Foam_gpuDgCompressibleFixedValueBoundaryFieldConfig_H
#define Foam_gpuDgCompressibleFixedValueBoundaryFieldConfig_H
#include "label.H"
#include "scalar.H"
namespace Foam 
{ 
    struct dgDeviceCompressibleFixedValueBoundaryFieldParams 
    { 
        scalar pValue; 
        scalar TValue; 
        scalar UValue[3]; 
    }; 
}
#endif
