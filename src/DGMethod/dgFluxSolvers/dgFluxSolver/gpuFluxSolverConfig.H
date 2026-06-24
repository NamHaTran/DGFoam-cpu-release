/*---------------------------------------------------------------------------*\
  Trivially-copyable DG flux-solver configuration for GPU execution.
\*---------------------------------------------------------------------------*/

#ifndef Foam_gpuFluxSolverConfig_H
#define Foam_gpuFluxSolverConfig_H

#include "label.H"
#include "../convectiveFluxSolver/approximateRiemannFluxSolver/centralSchemes/central/gpuCentralConfig.H"
#include "../convectiveFluxSolver/approximateRiemannFluxSolver/centralSchemes/LaxFriedrichs/gpuLaxFriedrichsConfig.H"
#include "../convectiveFluxSolver/approximateRiemannFluxSolver/contactResolvingSchemes/AUSM/gpuAUSMConfig.H"
#include "../convectiveFluxSolver/approximateRiemannFluxSolver/contactResolvingSchemes/HLLC/gpuHLLCConfig.H"
#include "../convectiveFluxSolver/approximateRiemannFluxSolver/contactResolvingSchemes/HLLE/gpuHLLEConfig.H"
#include "../convectiveFluxSolver/approximateRiemannFluxSolver/contactResolvingSchemes/Roe/gpuRoeConfig.H"
#include "../convectiveFluxSolver/exactRiemannFluxSolver/ExactToro/gpuExactToroConfig.H"
#include "../diffusiveFluxSolver/centralPenalty/gpuCentralPenaltyConfig.H"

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
