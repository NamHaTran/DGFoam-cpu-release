# DGFoam model-ID framework

The framework supplies OpenFOAM-style static registration on the CPU and a
shared X-macro manifest for compile-time GPU dispatch. A complete identity is
the pair `(familyId, modelId)`. Every family has a positive, globally unique
`familyId`; model ID `0` is reserved automatically for its base class.

Libraries using the framework must add:

```makefile
EXE_INC += \
    -I$(DG_SRC)/DGCore/DGFoam/idHandling/lnInclude

LIB_LIBS += \
    -lDGFoamIdHandling
```

## 1. Declare a family

Declare the family tag before its base class. A GPU upload policy is optional.

```cpp
namespace Foam
{

struct gpuExampleFamilyPolicy;

DGF_DECLARE_MODEL_FAMILY(exampleFamily, 4);
DGF_ENABLE_MODEL_FAMILY_FOR_GPU(exampleFamily, gpuExampleFamilyPolicy);

class exampleBase
{
public:

    TypeName("exampleBase");

    DGF_MODEL_ID_INTERFACE(exampleFamily);
};

}
```

Define the family once in the base implementation file:

```cpp
DGF_DEFINE_MODEL_FAMILY(exampleFamily);
```

`DGF_MODEL_ID_INTERFACE` returns model ID `0` for an object whose runtime type
is the base type. For a derived runtime type, it obtains the ID from the family
registry. Concrete classes do not override `modelId()`.

## 2. Define the shared manifest

Forward-declare all CPU and GPU types, define one manifest, and expand its
traits in namespace `Foam`:

```cpp
class exampleFixedValue;
class exampleCpuOnly;

namespace gpuExample
{
struct FixedValue;
}

#define DGF_EXAMPLE_MODELS(Model)                                    \
    Model                                                            \
    (                                                                \
        exampleFamily,                                               \
        exampleFixedValue,                                           \
        gpuExample::FixedValue,                                      \
        1,                                                           \
        GPU_REQUIRED                                                 \
    )                                                                \
    Model                                                            \
    (                                                                \
        exampleFamily,                                               \
        exampleCpuOnly,                                              \
        void,                                                        \
        2,                                                           \
        CPU_ONLY                                                     \
    )

DGF_DECLARE_MODEL_MANIFEST(DGF_EXAMPLE_MODELS);
```

The manifest is the only location containing concrete numeric IDs. Duplicate
GPU IDs generate duplicate `switch` cases when dispatch is compiled; runtime
registries also reject duplicate CPU or GPU IDs during library initialization.

## 3. Register a concrete CPU model

Use the combined macro next to `defineTypeNameAndDebug` in the concrete `.C`
file:

```cpp
defineTypeNameAndDebug(exampleFixedValue, 0);

DGF_ADD_TO_RUNTIME_SELECTION_AND_MODEL_ID_TABLE
(
    exampleBase,
    exampleFixedValue,
    dictionary,
    exampleFamily
);
```

The macro takes its ID and GPU capability from the manifest. It is therefore
not possible for the runtime-selection registration to use a different ID.

After a factory constructs a concrete object, it can validate both levels with:

```cpp
idHandling::validateModelObject<exampleFamily>(*model);
```

Template variants are available as
`DGF_ADD_TEMPLATE_TO_RUNTIME_SELECTION_AND_MODEL_ID_TABLE` and
`DGF_ADD_TEMPLATED_TO_RUNTIME_SELECTION_AND_MODEL_ID_TABLE`.

When several template specializations represent one logical model and share
one runtime `TypeName`, put a non-templated key type in the manifest and use
the `_AS` variants. For example:

```cpp
struct generalFixedValueModelId;

// The manifest row uses generalFixedValueModelId as its CpuModel key.
DGF_ADD_TEMPLATED_TO_RUNTIME_SELECTION_AND_MODEL_ID_TABLE_AS
(
    dgGeneralBoundaryField,
    dgGeneralFixedValueBoundaryField,
    scalar,
    dictionary,
    generalBoundaryFamily,
    generalFixedValueModelId
);
```

Identical registrations from different template specializations are folded
into one logical CPU entry; conflicting IDs or capabilities remain fatal.

## 4. Register the compiled GPU table

After including the concrete GPU model definitions, expand the manifest once
in a host translation unit belonging to the GPU interface:

```cpp
DGF_DEFINE_GPU_MODEL_TABLE(exampleFamily, DGF_EXAMPLE_MODELS);
```

CPU-only rows are omitted. GPU rows cannot be declared unless their family has
been enabled with `DGF_ENABLE_MODEL_FAMILY_FOR_GPU`.

## 5. Generate device dispatch

The family supplies an adapter describing its uniform device operation:

```cpp
struct ExampleDispatcher
{
    template<class GpuModel>
    __device__ static void invoke(ExampleContext& context)
    {
        GpuModel::update(context);
    }
};

DGF_DEFINE_GPU_MODEL_DISPATCH
(
    dispatchExampleModel,
    DGF_EXAMPLE_MODELS,
    ExampleDispatcher,
    ExampleContext
);
```

The generated function returns `true` after dispatch and `false` for an
unsupported ID. All GPU model definitions referenced by the manifest must be
visible when the dispatch is compiled.

## 6. Finalize and upload

Static registration must not call CUDA. After all runtime libraries are loaded
and the GPU interface owns a device buffer, finalize and upload the table:

```cpp
idHandling::finalizeAndUploadModelFamily<exampleFamily>();
```

The configured policy must implement:

```cpp
struct gpuExampleFamilyPolicy
{
    static void upload
    (
        label familyId,
        const List<idHandling::deviceModelIdEntry>& table
    );
};
```

Alternatively, pass an uploader callable directly:

```cpp
idHandling::finalizeAndUploadModelFamily<exampleFamily>
(
    [](const label familyId, const auto& table)
    {
        // Copy table into the interface-owned device buffer.
    }
);
```

Finalization checks that every `GPU_REQUIRED` CPU model has a compiled GPU
registration and that every compiled GPU ID belongs to a registered CPU model.
Registration after finalization is rejected.

The uploaded buffer can be exposed to kernels with
`idHandling::deviceModelIdTableView`. Its `contains()` member is callable from
both host and device code. The table contains metadata only; device code is
still compiled through the manifest-generated dispatch.

After the policy uploads a contiguous buffer, construct its view with:

```cpp
const auto view =
    idHandling::makeDeviceModelIdTableView<exampleFamily>
    (
        deviceEntries,
        nDeviceEntries
    );
```

## Constraints

- Family and model IDs must be explicit, positive, and stable.
- Invoke family and manifest declaration macros in namespace `Foam`.
- Invoke each `DGF_DEFINE_MODEL_FAMILY` and `DGF_DEFINE_GPU_MODEL_TABLE` once.
- Runtime-loaded CPU models can register only before GPU finalization.
- Adding a GPU model requires rebuilding the CUDA dispatch translation unit.
- Intermediate abstract classes need no concrete ID unless they form an
  independently selected family.
- With multiple inheritance, explicitly select the single family that owns the
  runtime model identity.
