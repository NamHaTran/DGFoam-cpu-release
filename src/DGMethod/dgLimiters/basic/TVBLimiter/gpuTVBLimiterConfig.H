#ifndef Foam_gpuTVBLimiterConfig_H
#define Foam_gpuTVBLimiterConfig_H

#include "label.H"
#include "scalar.H"
#include "gpuLimiterConfigWriteContext.H"

namespace Foam
{

struct dgDeviceTVBLimiterParams
{
    scalar M;
    scalar tolerance;
    label includeBoundaryFaces;
};

/** Serialize TVB limiter parameters through the manifest hook. */
inline void writeGpuLimiterConfig
(
    idRegistry::modelTag<gpuLimiter::TVBLimiter>,
    const gpuLimiterConfigWriteContext& context,
    dgDeviceTVBLimiterParams& params
)
{
    const dictionary& dict = context.dict;
    params.M = dict.lookupOrDefault<scalar>("M", 50.0);
    params.tolerance = dict.lookupOrDefault<scalar>("tolerance", 1.0e-10);
    params.includeBoundaryFaces =
        dict.lookupOrDefault<bool>("includeBoundaryFaces", true);
}

} // End namespace Foam

#endif
