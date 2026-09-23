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

File
    modelIdMacros.H

Description
    OpenFOAM-style declaration and registration macros for model-ID families.

\*---------------------------------------------------------------------------*/

#ifndef Foam_idRegistry_modelIdMacros_H
#define Foam_idRegistry_modelIdMacros_H

#include "modelIdRegistry.H"
#include "addToRunTimeSelectionTable.H"

#define DGF_ID_DETAIL_CAT_IMPL(a, b) a##b
#define DGF_ID_DETAIL_CAT(a, b) DGF_ID_DETAIL_CAT_IMPL(a, b)
#define DGF_ID_DETAIL_STRING_IMPL(value) #value
#define DGF_ID_DETAIL_STRING(value) DGF_ID_DETAIL_STRING_IMPL(value)

/*---------------------------------------------------------------------------*\
                         Model-family declarations
\*---------------------------------------------------------------------------*/

/**
 * Declare a family tag and its stable positive family ID.
 * Invoke this macro in namespace Foam before declaring the base class.
 */
#define DGF_DECLARE_MODEL_FAMILY(Family, FamilyId)                            \
    struct Family {};                                                        \
    namespace idRegistry                                                     \
    {                                                                        \
        template<>                                                           \
        struct familyTraits<Family>                                          \
        {                                                                    \
            static_assert((FamilyId) > 0, "Family IDs must be positive");    \
            static constexpr ::Foam::label familyId = (FamilyId);            \
            static const char* name() { return #Family; }                    \
        };                                                                   \
    }


/**
 * Enable GPU registration for a family and associate its upload policy.
 * Invoke this macro in namespace Foam after declaring the policy type.
 */
#define DGF_ENABLE_MODEL_FAMILY_FOR_GPU(Family, Policy)                       \
    namespace idRegistry                                                     \
    {                                                                        \
        template<>                                                           \
        struct gpuFamilyTraits<Family>                                       \
        {                                                                    \
            static constexpr bool enabled = true;                            \
            using policy = Policy;                                           \
        };                                                                   \
    }


/** Define the process-wide static registrar for one declared family. */
#define DGF_DEFINE_MODEL_FAMILY(Family)                                       \
    namespace                                                                \
    {                                                                        \
        ::Foam::idRegistry::modelFamilyRegistrar<Family>                     \
            DGF_ID_DETAIL_CAT(addModelFamily_, Family);                      \
    }


/**
 * Add the common family/model-ID interface to a runtime-polymorphic base.
 * The base class itself returns model ID 0; derived runtime types are looked
 * up in the family registry populated by their translation units.
 */
#define DGF_MODEL_ID_INTERFACE(Family)                                        \
    static constexpr ::Foam::label staticModelFamilyId()                     \
    {                                                                        \
        return ::Foam::idRegistry::familyTraits<Family>::familyId;           \
    }                                                                        \
                                                                             \
    virtual ::Foam::label modelFamilyId() const                              \
    {                                                                        \
        return staticModelFamilyId();                                        \
    }                                                                        \
                                                                             \
    virtual ::Foam::label modelId() const                                    \
    {                                                                        \
        const ::Foam::word selectedType(this->type());                       \
        if (selectedType == typeName)                                        \
        {                                                                    \
            return 0;                                                        \
        }                                                                    \
        return ::Foam::idRegistry::modelIdRegistry<Family>::                 \
            modelIdForType(selectedType);                                    \
    }


/*---------------------------------------------------------------------------*\
                          Shared manifest expansion
\*---------------------------------------------------------------------------*/

#define DGF_ID_DETAIL_CAPABILITY_CPU_ONLY                                     \
    ::Foam::idRegistry::modelCapability::cpuOnly
#define DGF_ID_DETAIL_CAPABILITY_GPU_REQUIRED                                 \
    ::Foam::idRegistry::modelCapability::gpuRequired

#define DGF_ID_DETAIL_DECLARE_GPU_TRAITS_CPU_ONLY(Family, CpuModel, GpuModel, ModelId, Params, ...)

#define DGF_ID_DETAIL_DECLARE_GPU_TRAITS_GPU_REQUIRED(Family, CpuModel, GpuModel, ModelId, Params, ...) \
    namespace idRegistry                                                     \
    {                                                                        \
        static_assert                                                        \
        (                                                                    \
            gpuFamilyTraits<Family>::enabled,                                \
            "GPU model belongs to a family not enabled for GPU"             \
        );                                                                   \
                                                                             \
        template<>                                                           \
        struct gpuModelTraits<Family, GpuModel>                              \
        {                                                                    \
            static constexpr ::Foam::label modelId = (ModelId);              \
            using cpuModel = CpuModel;                                       \
        };                                                                   \
                                                                             \
        template<>                                                           \
        struct gpuRegistrationTraits<GpuModel>                               \
        {                                                                    \
            using family = Family;                                           \
            using cpuModel = CpuModel;                                       \
            using params = Params;                                           \
            static constexpr ::Foam::label modelId = (ModelId);              \
        };                                                                   \
    }

#define DGF_ID_DETAIL_EXPAND_GPU_TRAITS(Capability, Family, CpuModel, GpuModel, ModelId, Params, ...) \
    DGF_ID_DETAIL_CAT                                                        \
    (                                                                        \
        DGF_ID_DETAIL_DECLARE_GPU_TRAITS_,                                   \
        Capability                                                           \
    )(Family, CpuModel, GpuModel, ModelId, Params, __VA_ARGS__)

#define DGF_ID_DETAIL_DECLARE_MODEL_TRAITS(Family, CpuModel, GpuModel, ModelId, Capability, Params, ...) \
    namespace idRegistry                                                     \
    {                                                                        \
        template<>                                                           \
        struct modelTraits<Family, CpuModel>                                 \
        {                                                                    \
            static_assert((ModelId) > 0, "Concrete model IDs must be positive"); \
            static constexpr ::Foam::label modelId = (ModelId);              \
            static constexpr modelCapability capability =                    \
                DGF_ID_DETAIL_CAT(DGF_ID_DETAIL_CAPABILITY_, Capability);     \
            using gpuModel = GpuModel;                                       \
        };                                                                   \
                                                                             \
        template<>                                                           \
        struct cpuRegistrationTraits<CpuModel>                               \
        {                                                                    \
            using family = Family;                                           \
            using gpuModel = GpuModel;                                       \
            using params = Params;                                           \
            static constexpr ::Foam::label modelId = (ModelId);              \
            static constexpr modelCapability capability =                    \
                DGF_ID_DETAIL_CAT(DGF_ID_DETAIL_CAPABILITY_, Capability);     \
        };                                                                   \
    }                                                                        \
    DGF_ID_DETAIL_EXPAND_GPU_TRAITS                                          \
    (                                                                        \
        Capability, Family, CpuModel, GpuModel, ModelId, Params, __VA_ARGS__ \
    )

#define DGF_ID_DETAIL_MODEL_ID_CASE(Family, CpuModel, GpuModel, ModelId, Capability, Params, ...) \
    case (ModelId):                                                          \
        break;


/**
 * Generate CPU and GPU traits from an X-macro manifest.
 * Each manifest row must have the signature
 * Model(Family, CpuModel, GpuModel, positiveId, Capability, Params, ...).
 */
#define DGF_DECLARE_MODEL_MANIFEST(Manifest)                                  \
    Manifest(DGF_ID_DETAIL_DECLARE_MODEL_TRAITS)                             \
    namespace idRegistry                                                     \
    {                                                                        \
        namespace detail                                                     \
        {                                                                    \
            inline void DGF_ID_DETAIL_CAT(checkModelIds_, Manifest)          \
            (const ::Foam::label id)                                         \
            {                                                                \
                switch (id)                                                  \
                {                                                            \
                    case 0:                                                  \
                        break;                                               \
                    Manifest(DGF_ID_DETAIL_MODEL_ID_CASE)                    \
                    default:                                                 \
                        break;                                               \
                }                                                            \
            }                                                                \
        }                                                                    \
    }


/*---------------------------------------------------------------------------*\
                       Concrete CPU model registration
\*---------------------------------------------------------------------------*/

/** Register one concrete CPU model against an explicit manifest model key. */
#define DGF_ADD_TO_MODEL_ID_TABLE_AS(Family, ThisType, ManifestModel)         \
    ::Foam::idRegistry::modelIdRegistrar                                    \
    <                                                                        \
        Family,                                                              \
        ThisType,                                                            \
        ManifestModel                                                        \
    >                                                                        \
        DGF_ID_DETAIL_CAT                                                    \
        (                                                                    \
            DGF_ID_DETAIL_CAT(addModelId_, ThisType),                        \
            DGF_ID_DETAIL_CAT(_to_, Family)                                  \
        )


/** Register one concrete CPU model using its own manifest-generated traits. */
#define DGF_ADD_TO_MODEL_ID_TABLE(Family, ThisType)                           \
    DGF_ADD_TO_MODEL_ID_TABLE_AS(Family, ThisType, ThisType)


/** Register both an OpenFOAM constructor and the model ID in one statement. */
#define DGF_REGISTER_MODEL(BaseType, ThisType, ArgNames)                     \
    addToRunTimeSelectionTable(BaseType, ThisType, ArgNames);                \
    ::Foam::idRegistry::modelIdRegistrar                                    \
    <                                                                        \
        typename ::Foam::idRegistry::cpuRegistrationTraits<ThisType>::family, \
        ThisType                                                            \
    >                                                                        \
        DGF_ID_DETAIL_CAT(addRegisteredModelId_, ThisType)


/** Template-type variant matching addTemplateToRunTimeSelectionTable. */
#define DGF_ADD_TEMPLATE_TO_RUNTIME_SELECTION_AND_MODEL_ID_TABLE(BaseType, ThisType, Targ, ArgNames, Family) \
    addTemplateToRunTimeSelectionTable(BaseType, ThisType, Targ, ArgNames);  \
    ::Foam::idRegistry::modelIdRegistrar                                    \
    <                                                                        \
        Family,                                                              \
        ThisType<Targ>                                                       \
    >                                                                        \
        DGF_ID_DETAIL_CAT                                                    \
        (                                                                    \
            DGF_ID_DETAIL_CAT(addTemplateModelId_, ThisType),                \
            DGF_ID_DETAIL_CAT(Targ, DGF_ID_DETAIL_CAT(_to_, Family))         \
        )


/** Templated-base variant matching addTemplatedToRunTimeSelectionTable. */
#define DGF_ADD_TEMPLATED_TO_RUNTIME_SELECTION_AND_MODEL_ID_TABLE(BaseType, ThisType, Targ, ArgNames, Family) \
    addTemplatedToRunTimeSelectionTable(BaseType, ThisType, Targ, ArgNames); \
    ::Foam::idRegistry::modelIdRegistrar                                    \
    <                                                                        \
        Family,                                                              \
        ThisType<Targ>                                                       \
    >                                                                        \
        DGF_ID_DETAIL_CAT                                                    \
        (                                                                    \
            DGF_ID_DETAIL_CAT(addTemplatedModelId_, ThisType),               \
            DGF_ID_DETAIL_CAT(Targ, DGF_ID_DETAIL_CAT(_to_, Family))         \
        )


/**
 * Template-type registration using one non-templated manifest model key.
 * Use this form when several Type specializations share one logical model ID.
 */
#define DGF_ADD_TEMPLATE_TO_RUNTIME_SELECTION_AND_MODEL_ID_TABLE_AS(BaseType, ThisType, Targ, ArgNames, Family, ManifestModel) \
    addTemplateToRunTimeSelectionTable(BaseType, ThisType, Targ, ArgNames);  \
    ::Foam::idRegistry::modelIdRegistrar                                    \
    <                                                                        \
        Family,                                                              \
        ThisType<Targ>,                                                      \
        ManifestModel                                                        \
    >                                                                        \
        DGF_ID_DETAIL_CAT                                                    \
        (                                                                    \
            DGF_ID_DETAIL_CAT(addTemplateModelId_, ThisType),                \
            DGF_ID_DETAIL_CAT(Targ, DGF_ID_DETAIL_CAT(_to_, Family))         \
        )


/** Templated-base variant using one non-templated manifest model key. */
#define DGF_ADD_TEMPLATED_TO_RUNTIME_SELECTION_AND_MODEL_ID_TABLE_AS(BaseType, ThisType, Targ, ArgNames, Family, ManifestModel) \
    addTemplatedToRunTimeSelectionTable(BaseType, ThisType, Targ, ArgNames); \
    ::Foam::idRegistry::modelIdRegistrar                                    \
    <                                                                        \
        Family,                                                              \
        ThisType<Targ>,                                                      \
        ManifestModel                                                        \
    >                                                                        \
        DGF_ID_DETAIL_CAT                                                    \
        (                                                                    \
            DGF_ID_DETAIL_CAT(addTemplatedModelId_, ThisType),               \
            DGF_ID_DETAIL_CAT(Targ, DGF_ID_DETAIL_CAT(_to_, Family))         \
        )


/*---------------------------------------------------------------------------*\
                         Compiled GPU model table
\*---------------------------------------------------------------------------*/

#define DGF_ID_DETAIL_REGISTER_GPU_CPU_ONLY(Family, CpuModel, GpuModel, ModelId, ...)

#define DGF_ID_DETAIL_REGISTER_GPU_GPU_REQUIRED(Family, CpuModel, GpuModel, ModelId, ...) \
    static_assert                                                        \
    (                                                                    \
        sizeof(GpuModel) > 0,                                            \
        "GPU model table requires a complete GPU implementation type"   \
    );                                                                   \
    static_assert                                                        \
    (                                                                    \
        ::Foam::idRegistry::gpuModelTraits                               \
        <                                                                \
            Family,                                                      \
            GpuModel                                                     \
        >::modelId == (ModelId),                                         \
        "GPU model trait and manifest IDs differ"                       \
    );                                                                   \
    ::Foam::idRegistry::modelIdRegistry<Family>::addGpuModel                 \
    (                                                                        \
        DGF_ID_DETAIL_STRING(GpuModel),                                      \
        (ModelId)                                                            \
    );

#define DGF_ID_DETAIL_REGISTER_GPU_MODEL(Family, CpuModel, GpuModel, ModelId, Capability, ...) \
    DGF_ID_DETAIL_CAT                                                        \
    (                                                                        \
        DGF_ID_DETAIL_REGISTER_GPU_,                                         \
        Capability                                                           \
    )(Family, CpuModel, GpuModel, ModelId, __VA_ARGS__)


/**
 * Define one static GPU-model registrar by expanding the shared manifest.
 * Invoke exactly once in a GPU registry translation unit for each family.
 * CPU/GPU validation remains deferred until the GPU interface finalizes it.
 */
#define DGF_DEFINE_GPU_MODEL_TABLE(Family, Manifest)                          \
    namespace                                                               \
    {                                                                       \
        struct DGF_ID_DETAIL_CAT(Family, GpuModelTableRegistrar)             \
        {                                                                   \
            DGF_ID_DETAIL_CAT(Family, GpuModelTableRegistrar)()             \
            {                                                               \
                static_assert                                               \
                (                                                           \
                    ::Foam::idRegistry::gpuFamilyTraits<Family>::enabled,   \
                    "Cannot define a GPU table for a CPU-only family"       \
                );                                                          \
                Manifest(DGF_ID_DETAIL_REGISTER_GPU_MODEL)                   \
            }                                                               \
        };                                                                  \
                                                                            \
        DGF_ID_DETAIL_CAT(Family, GpuModelTableRegistrar)                    \
            DGF_ID_DETAIL_CAT(addGpuModelTable_, Family);                   \
    }

#endif

// ************************************************************************* //
