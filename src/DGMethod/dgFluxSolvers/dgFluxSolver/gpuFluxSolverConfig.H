/*---------------------------------------------------------------------------*\
  Trivially-copyable DG flux-solver configuration for GPU execution.
\*---------------------------------------------------------------------------*/

#ifndef Foam_gpuFluxSolverConfig_H
#define Foam_gpuFluxSolverConfig_H

#include "label.H"
#include "gpuCentralConfig.H"
#include "gpuLaxFriedrichsConfig.H"
#include "gpuAUSMConfig.H"
#include "gpuHLLCConfig.H"
#include "gpuHLLEConfig.H"
#include "gpuRoeConfig.H"
#include "gpuExactToroConfig.H"
#include "gpuCentralPenaltyConfig.H"

#include <type_traits>

namespace Foam
{
struct dgDeviceConvectiveFluxSolverConfig
{
    label modelId;
    union
    {
        dgDeviceCentralFluxSolverParams central;
        dgDeviceLaxFriedrichsFluxSolverParams LaxFriedrichs;
        dgDeviceAUSMFluxSolverParams AUSM;
        dgDeviceHLLCFluxSolverParams HLLC;
        dgDeviceHLLEFluxSolverParams HLLE;
        dgDeviceRoeFluxSolverParams Roe;
        dgDeviceExactToroFluxSolverParams ExactToro;
    } params;
};

struct dgDeviceDiffusiveFluxSolverConfig
{
    label modelId;
    union { dgDeviceCentralPenaltyFluxSolverParams dgCentralPenalty; } params;
};

struct dgDeviceFluxSolverConfig
{
    label familyId;
    union
    {
        dgDeviceConvectiveFluxSolverConfig convective;
        dgDeviceDiffusiveFluxSolverConfig diffusive;
    } solver;
};

static_assert
(
    std::is_trivially_copyable<dgDeviceFluxSolverConfig>::value,
    "dgDeviceFluxSolverConfig must remain directly copyable to device memory"
);
}

#endif
