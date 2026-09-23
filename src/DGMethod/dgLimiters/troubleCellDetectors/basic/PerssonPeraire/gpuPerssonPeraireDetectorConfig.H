#ifndef Foam_gpuPerssonPeraireDetectorConfig_H
#define Foam_gpuPerssonPeraireDetectorConfig_H

#include "scalar.H"
#include "gpuTroubleCellDetectorConfigWriteContext.H"

#include <cmath>

namespace Foam
{

struct dgDevicePerssonPeraireDetectorParams
{
    scalar s0;
    scalar kappa;
};

/** Serialize Persson-Peraire detector parameters through the manifest hook. */
inline void writeGpuTroubleCellDetectorConfig
(
    idRegistry::modelTag<gpuTroubleCellDetector::PerssonPeraire>,
    const gpuTroubleCellDetectorConfigWriteContext& context,
    dgDevicePerssonPeraireDetectorParams& params
)
{
    const dictionary& dict = context.dict;
    const scalar Se0 = 1.0/std::pow(scalar(context.pOrder + 1), 4.0);
    const scalar defaultS0 = std::log10(max(Se0, VSMALL));

    params.s0 = dict.lookupOrDefault<scalar>("s0", defaultS0);
    params.kappa = dict.lookupOrDefault<scalar>("kappa", 1.0);
}

} // End namespace Foam

#endif
