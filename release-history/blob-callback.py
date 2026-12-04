blob.data = blob.data.replace(
    b'#include "gpuModelIdDispatch.H"',
    b'// CPU model IDs from the runtime-selection manifest.\n#define DGF_CPU_MODEL_ID(Family, CpuModel) \\\n    (::Foam::idRegistry::modelTraits<Family, CpuModel>::modelId)'
)
