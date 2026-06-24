#ifndef Foam_gpuDgCompressibleRiemannInvariantBoundaryFieldConfig_H
#define Foam_gpuDgCompressibleRiemannInvariantBoundaryFieldConfig_H
#include "label.H"
#include "scalar.H"
namespace Foam { struct dgDeviceCompressibleRiemannInvariantBoundaryFieldParams 
    {
        scalar pInf; 
        scalar TInf; 
        scalar UInf[3]; 
        label fallbackToZeroGradientIfTangential; 
        scalar tangentialAngleTolDeg; 
        scalar tangentialMinSpeed; 
    }; 
}
#endif
