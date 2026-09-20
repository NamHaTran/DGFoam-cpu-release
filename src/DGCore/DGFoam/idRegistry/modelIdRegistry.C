/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2024 OpenCFD Ltd.
    Copyright (C) 2024-2026 Ha Nam Tran
-------------------------------------------------------------------------------
License
    This file is part of DGFoam.

    DGFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    DGFoam is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "modelIdRegistry.H"

namespace Foam
{
namespace idRegistry
{
namespace
{

/*---------------------------------------------------------------------------*\
                        Class modelFamilyState
\*---------------------------------------------------------------------------*/

/** Hold all process-wide registrations belonging to one model family. */
class modelFamilyState
{
public:

    modelFamilyEntry family;
    DynamicList<cpuModelIdEntry> cpuModels;
    DynamicList<gpuModelIdEntry> gpuModels;
    bool finalized;

    modelFamilyState
    (
        const word& familyName,
        const label familyId,
        const bool gpuEnabled
    )
    :
        family{familyName, familyId, gpuEnabled},
        cpuModels(),
        gpuModels(),
        finalized(false)
    {}
};


/** Own process-wide family records for the lifetime of the application. */
class modelIdDatabaseStorage
{
public:

    DynamicList<modelFamilyState*> families;

    modelIdDatabaseStorage()
    :
        families()
    {}

    ~modelIdDatabaseStorage()
    {
        forAll(families, familyI)
        {
            delete families[familyI];
        }
    }
};


/** Return storage initialized on first use, independent of DSO load order. */
modelIdDatabaseStorage& databaseStorage()
{
    static modelIdDatabaseStorage storage;
    return storage;
}


/** Find a family by name or numeric ID, validating either partial match. */
modelFamilyState* findFamily
(
    const word& familyName,
    const label familyId
)
{
    const DynamicList<modelFamilyState*>& families = databaseStorage().families;

    forAll(families, familyI)
    {
        modelFamilyState* state = families[familyI];

        if
        (
            state->family.familyName == familyName
         || state->family.familyId == familyId
        )
        {
            if
            (
                state->family.familyName != familyName
             || state->family.familyId != familyId
            )
            {
                FatalErrorInFunction
                    << "Conflicting model-family identity: requested name "
                    << familyName << " with ID " << familyId
                    << ", but the existing record is "
                    << state->family.familyName << " with ID "
                    << state->family.familyId << exit(FatalError);
            }

            return state;
        }
    }

    return nullptr;
}


/** Return an existing family record or create it on first registration. */
modelFamilyState& ensureFamilyState
(
    const word& familyName,
    const label familyId,
    const bool gpuEnabled
)
{
    if (familyId <= 0)
    {
        FatalErrorInFunction
            << "Model family " << familyName << " uses invalid family ID "
            << familyId << ". Family IDs must be positive; model ID 0 is "
            << "reserved for each base class." << exit(FatalError);
    }

    modelFamilyState* state = findFamily(familyName, familyId);

    if (state)
    {
        if (state->family.gpuEnabled != gpuEnabled)
        {
            FatalErrorInFunction
                << "Model family " << familyName
                << " was registered with inconsistent GPU capability"
                << exit(FatalError);
        }

        return *state;
    }

    state = new modelFamilyState(familyName, familyId, gpuEnabled);
    databaseStorage().families.append(state);
    return *state;
}


/** Return an existing family after it has been established. */
modelFamilyState& getFamilyState
(
    const word& familyName,
    const label familyId
)
{
    modelFamilyState* state = findFamily(familyName, familyId);

    if (!state)
    {
        FatalErrorInFunction
            << "Model family " << familyName << " with ID " << familyId
            << " has not been registered" << exit(FatalError);
    }

    return *state;
}


/** Return true when a CPU entry owns the selected model ID. */
bool hasCpuModelId(const modelFamilyState& state, const label modelId)
{
    forAll(state.cpuModels, modelI)
    {
        if (state.cpuModels[modelI].modelId == modelId)
        {
            return true;
        }
    }

    return false;
}


/** Return true when a GPU entry owns the selected model ID. */
bool hasGpuModelId(const modelFamilyState& state, const label modelId)
{
    forAll(state.gpuModels, modelI)
    {
        if (state.gpuModels[modelI].modelId == modelId)
        {
            return true;
        }
    }

    return false;
}

} // End anonymous namespace


// * * * * * * * * * * * modelFamilyRegistry Functions * * * * * * * * * * * //

void modelFamilyRegistry::add
(
    const word& familyName,
    const label familyId,
    const bool gpuEnabled
)
{
    modelIdDatabase::ensureFamily(familyName, familyId, gpuEnabled);
}


List<modelFamilyEntry> modelFamilyRegistry::entries()
{
    return modelIdDatabase::familyEntries();
}


// * * * * * * * * * * * * modelIdDatabase Functions * * * * * * * * * * * //

void modelIdDatabase::ensureFamily
(
    const word& familyName,
    const label familyId,
    const bool gpuEnabled
)
{
    ensureFamilyState(familyName, familyId, gpuEnabled);
}


void modelIdDatabase::addCpuModel
(
    const word& familyName,
    const label familyId,
    const bool gpuEnabled,
    const cpuModelIdEntry& entry
)
{
    modelFamilyState& state =
        ensureFamilyState(familyName, familyId, gpuEnabled);

    if (state.finalized)
    {
        FatalErrorInFunction
            << "Cannot register CPU model " << entry.typeName << " in family "
            << familyName << " after GPU finalization" << exit(FatalError);
    }

    if (entry.modelId <= 0)
    {
        FatalErrorInFunction
            << "Concrete CPU model " << entry.typeName << " in family "
            << familyName << " uses invalid model ID " << entry.modelId
            << ". ID 0 is reserved for the base class." << exit(FatalError);
    }

    forAll(state.cpuModels, modelI)
    {
        const cpuModelIdEntry& existing = state.cpuModels[modelI];

        if (existing.typeName == entry.typeName)
        {
            if
            (
                existing.modelId == entry.modelId
             && existing.capability == entry.capability
            )
            {
                return;
            }

            FatalErrorInFunction
                << "CPU model type " << entry.typeName << " in family "
                << familyName << " was registered with inconsistent IDs or "
                << "GPU capability" << exit(FatalError);
        }

        if (existing.modelId == entry.modelId)
        {
            FatalErrorInFunction
                << "CPU models " << existing.typeName << " and "
                << entry.typeName << " in family " << familyName
                << " both use model ID " << entry.modelId << exit(FatalError);
        }
    }

    state.cpuModels.append(entry);
}


void modelIdDatabase::addGpuModel
(
    const word& familyName,
    const label familyId,
    const bool gpuEnabled,
    const gpuModelIdEntry& entry
)
{
    modelFamilyState& state =
        ensureFamilyState(familyName, familyId, gpuEnabled);

    if (!state.family.gpuEnabled)
    {
        FatalErrorInFunction
            << "Cannot register GPU implementation " << entry.implementationName
            << " because family " << familyName << " is CPU-only"
            << exit(FatalError);
    }

    if (state.finalized)
    {
        FatalErrorInFunction
            << "Cannot register GPU implementation " << entry.implementationName
            << " in family " << familyName << " after finalization"
            << exit(FatalError);
    }

    if (entry.modelId <= 0)
    {
        FatalErrorInFunction
            << "GPU implementation " << entry.implementationName
            << " in family " << familyName << " uses invalid model ID "
            << entry.modelId << exit(FatalError);
    }

    forAll(state.gpuModels, modelI)
    {
        const gpuModelIdEntry& existing = state.gpuModels[modelI];

        if (existing.implementationName == entry.implementationName)
        {
            if (existing.modelId == entry.modelId)
            {
                return;
            }

            FatalErrorInFunction
                << "GPU implementation " << entry.implementationName
                << " in family " << familyName
                << " was registered with inconsistent model IDs"
                << exit(FatalError);
        }

        if (existing.modelId == entry.modelId)
        {
            FatalErrorInFunction
                << "GPU implementations " << existing.implementationName
                << " and " << entry.implementationName << " in family "
                << familyName << " both use model ID " << entry.modelId
                << exit(FatalError);
        }
    }

    state.gpuModels.append(entry);
}


label modelIdDatabase::modelIdForType
(
    const word& familyName,
    const label familyId,
    const word& typeName
)
{
    const modelFamilyState& state = getFamilyState(familyName, familyId);

    forAll(state.cpuModels, modelI)
    {
        if (state.cpuModels[modelI].typeName == typeName)
        {
            return state.cpuModels[modelI].modelId;
        }
    }

    FatalErrorInFunction
        << "Runtime type " << typeName << " is not registered in model family "
        << familyName << exit(FatalError);

    return 0;
}


bool modelIdDatabase::isConcreteModelId
(
    const word& familyName,
    const label familyId,
    const label modelId
)
{
    return modelId > 0
        && hasCpuModelId(getFamilyState(familyName, familyId), modelId);
}


void modelIdDatabase::finalizeGpu
(
    const word& familyName,
    const label familyId
)
{
    modelFamilyState& state = getFamilyState(familyName, familyId);

    if (!state.family.gpuEnabled)
    {
        FatalErrorInFunction
            << "Cannot finalize CPU-only model family " << familyName
            << " for GPU execution" << exit(FatalError);
    }

    if (state.finalized)
    {
        return;
    }

    forAll(state.cpuModels, modelI)
    {
        const cpuModelIdEntry& entry = state.cpuModels[modelI];

        if
        (
            entry.capability == modelCapability::gpuRequired
         && !hasGpuModelId(state, entry.modelId)
        )
        {
            FatalErrorInFunction
                << "CPU model " << entry.typeName << " in GPU-enabled family "
                << familyName << " requires GPU model ID " << entry.modelId
                << ", but no compiled GPU implementation registered it"
                << exit(FatalError);
        }
    }

    forAll(state.gpuModels, modelI)
    {
        const gpuModelIdEntry& entry = state.gpuModels[modelI];

        if (!hasCpuModelId(state, entry.modelId))
        {
            FatalErrorInFunction
                << "GPU implementation " << entry.implementationName
                << " in family " << familyName << " registers model ID "
                << entry.modelId
                << ", but no concrete CPU model registered that ID"
                << exit(FatalError);
        }
    }

    state.finalized = true;
}


List<deviceModelIdEntry> modelIdDatabase::deviceTable
(
    const word& familyName,
    const label familyId
)
{
    modelFamilyState& state = getFamilyState(familyName, familyId);

    if (!state.finalized)
    {
        finalizeGpu(familyName, familyId);
    }

    List<deviceModelIdEntry> result(state.gpuModels.size());

    forAll(state.gpuModels, modelI)
    {
        result[modelI].modelId = state.gpuModels[modelI].modelId;
    }

    return result;
}


bool modelIdDatabase::finalized
(
    const word& familyName,
    const label familyId
)
{
    return getFamilyState(familyName, familyId).finalized;
}


List<modelFamilyEntry> modelIdDatabase::familyEntries()
{
    const DynamicList<modelFamilyState*>& families = databaseStorage().families;
    List<modelFamilyEntry> result(families.size());

    forAll(families, familyI)
    {
        result[familyI] = families[familyI]->family;
    }

    return result;
}

} // End namespace idRegistry
} // End namespace Foam

// ************************************************************************* //
