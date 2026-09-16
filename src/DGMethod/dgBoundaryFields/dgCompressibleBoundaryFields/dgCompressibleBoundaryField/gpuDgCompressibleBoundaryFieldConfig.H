/*---------------------------------------------------------------------------*\
  Trivially-copyable compressible DG boundary-condition configuration.
\*---------------------------------------------------------------------------*/

#ifndef Foam_gpuDgCompressibleBoundaryFieldConfig_H
#define Foam_gpuDgCompressibleBoundaryFieldConfig_H

#include "label.H"
#include "gpuDgCompressibleFixedValueBoundaryFieldConfig.H"
#include "gpuDgCompressibleZeroGradientBoundaryFieldConfig.H"
#include "gpuDgCompressibleSymmetryBoundaryFieldConfig.H"
#include "gpuDgCompressibleSlipWallBoundaryFieldConfig.H"
#include "gpuDgCompressibleAdiabaticWallBoundaryFieldConfig.H"
#include "gpuDgCompressibleIsothermoWallBoundaryFieldConfig.H"
#include "gpuDgCompressibleUSlipTJumpBoundaryFieldConfig.H"
#include "gpuDgCompressiblePressureOutflowBoundaryFieldConfig.H"
#include "gpuDgCompressiblePressureMachTemperatureBoundaryFieldConfig.H"
#include "gpuDgCompressibleRiemannInvariantBoundaryFieldConfig.H"
#include "gpuDgCompressibleMachInletKnudsenOutletCouplingBoundaryFieldConfig.H"

#include <type_traits>

namespace Foam
{
enum class dgDeviceBoundaryFluxApproach : label
{
    riemann = 0,
    prescribed = 1
};

struct dgDeviceCompressibleBoundaryFieldConfig
{
    label modelId;
    dgDeviceBoundaryFluxApproach approach;
    label additionalFixedValueOffset;
    label nAdditionalFixedValues;
    union
    {
        dgDeviceCompressibleFixedValueBoundaryFieldParams fixedValue;
        dgDeviceCompressibleZeroGradientBoundaryFieldParams zeroGradient;
        dgDeviceCompressibleSymmetryBoundaryFieldParams symmetry;
        dgDeviceCompressibleSlipWallBoundaryFieldParams slipWall;
        dgDeviceCompressibleAdiabaticWallBoundaryFieldParams adiabaticWall;
        dgDeviceCompressibleIsothermoWallBoundaryFieldParams isothermoWall;
        dgDeviceCompressibleUSlipTJumpBoundaryFieldParams uSlipTJump;
        dgDeviceCompressiblePressureOutflowBoundaryFieldParams pressureOutflow;
        dgDeviceCompressiblePressureMachTemperatureBoundaryFieldParams pressureMachTemperature;
        dgDeviceCompressibleRiemannInvariantBoundaryFieldParams riemannInvariant;
        dgDeviceCompressibleMachInletKnudsenOutletCouplingBoundaryFieldParams machInletKnudsenOutletCoupling;
    } params;
};

static_assert
(
    std::is_trivially_copyable<dgDeviceCompressibleBoundaryFieldConfig>::value,
    "dgDeviceCompressibleBoundaryFieldConfig must remain directly copyable to device memory"
);
}

#endif
