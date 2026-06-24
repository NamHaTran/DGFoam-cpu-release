#ifndef Foam_gpuDgCompressibleMachInletKnudsenOutletCouplingBoundaryFieldConfig_H
#define Foam_gpuDgCompressibleMachInletKnudsenOutletCouplingBoundaryFieldConfig_H
#include "label.H"
#include "scalar.H"
namespace Foam { struct dgDeviceCompressibleMachInletKnudsenOutletCouplingBoundaryFieldParams { label position; scalar Kn; scalar MachIn; scalar Tin; scalar Tout; scalar pressureRatio; scalar refL; scalar pOut; scalar pIn; scalar direction[3]; label usePatchNormalDirection; }; }
#endif
