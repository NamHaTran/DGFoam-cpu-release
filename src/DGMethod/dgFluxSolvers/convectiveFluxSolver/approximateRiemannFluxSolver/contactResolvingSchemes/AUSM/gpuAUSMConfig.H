#ifndef Foam_gpuAUSMConfig_H
#define Foam_gpuAUSMConfig_H
#include "label.H"
#include "scalar.H"
namespace Foam
{
struct dgDeviceAUSMFluxSolverParams
{
    label variant;
    scalar beta; scalar alpha; scalar Kp; scalar Ku; scalar sigma; scalar Mco;
    label usePressureMachCorrection;
    label useVelocityPressureCorrection;
};
}
#endif
