#ifndef Foam_gpuTimeStageConfig_H
#define Foam_gpuTimeStageConfig_H

#include "label.H"
#include "scalar.H"

namespace Foam
{

static constexpr label dgMaxTimeStateTerms = 4;
static constexpr label dgMaxTimeResidualTerms = 4;
static constexpr label dgTimeCurrentState = -1;
static constexpr label dgTimeNoOutputState = -1;

struct dgDeviceTimeStageConfig
{
    label nStateTerms;
    label stateSlot[dgMaxTimeStateTerms];
    scalar stateCoeff[dgMaxTimeStateTerms];

    label nResidualTerms;
    label residualSlot[dgMaxTimeResidualTerms];
    scalar residualCoeff[dgMaxTimeResidualTerms];

    label assemblyResidualSlot;
    unsigned int clearResidualMask;
    label outputStateSlot;
    label saveCurrentAsOld;
    label finalStage;
};

struct dgTimeSchemeStorageRequirements
{
    label nStages;
    label nStateSlots;
    label nResidualSlots;
};

} // End namespace Foam

#endif
