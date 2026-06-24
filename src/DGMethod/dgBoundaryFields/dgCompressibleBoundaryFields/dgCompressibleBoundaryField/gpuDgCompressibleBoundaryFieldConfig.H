/*---------------------------------------------------------------------------*\
  Trivially-copyable compressible DG boundary-condition configuration.
\*---------------------------------------------------------------------------*/

#ifndef Foam_gpuDgCompressibleBoundaryFieldConfig_H
#define Foam_gpuDgCompressibleBoundaryFieldConfig_H

#include "label.H"
#include "../basic/dgCompressibleFixedValueBoundaryField/gpuDgCompressibleFixedValueBoundaryFieldConfig.H"
#include "../basic/dgCompressibleZeroGradientBoundaryField/gpuDgCompressibleZeroGradientBoundaryFieldConfig.H"
#include "../basic/dgCompressibleSymmetryBoundaryField/gpuDgCompressibleSymmetryBoundaryFieldConfig.H"
#include "../basic/dgCompressibleSlipWallBoundaryField/gpuDgCompressibleSlipWallBoundaryFieldConfig.H"
#include "../basic/dgCompressibleAdiabaticWallBoundaryField/gpuDgCompressibleAdiabaticWallBoundaryFieldConfig.H"
#include "../basic/dgCompressibleIsothermoWallBoundaryField/gpuDgCompressibleIsothermoWallBoundaryFieldConfig.H"
#include "../basic/dgCompressiblePressureOutflowBoundaryField/gpuDgCompressiblePressureOutflowBoundaryFieldConfig.H"
#include "../basic/dgCompressiblePressureMachTemperatureBoundaryField/gpuDgCompressiblePressureMachTemperatureBoundaryFieldConfig.H"
#include "../basic/dgCompressibleRiemannInvariantBoundaryField/gpuDgCompressibleRiemannInvariantBoundaryFieldConfig.H"
#include "../derived/dgCompressibleMachInletKnudsenOutletCouplingBoundaryField/gpuDgCompressibleMachInletKnudsenOutletCouplingBoundaryFieldConfig.H"

#include <type_traits>

namespace Foam
{
struct dgDeviceCompressibleBoundaryFieldConfig
{
    label modelId;
    union
    {
        dgDeviceCompressibleFixedValueBoundaryFieldParams fixedValue;
        dgDeviceCompressibleZeroGradientBoundaryFieldParams zeroGradient;
        dgDeviceCompressibleSymmetryBoundaryFieldParams symmetry;
        dgDeviceCompressibleSlipWallBoundaryFieldParams slipWall;
        dgDeviceCompressibleAdiabaticWallBoundaryFieldParams adiabaticWall;
        dgDeviceCompressibleIsothermoWallBoundaryFieldParams isothermoWall;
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
