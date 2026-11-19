# Boundary Conditions

DGFoam boundary conditions are defined in:

```text
constant/boundaryConditions
```

This dictionary is separate from the OpenFOAM field files in `0/`. The field files are mainly used for reading and writing field data, while `constant/boundaryConditions` defines the physical DGFoam boundary behavior.

A typical compressible case has this structure:

```text
internalField
{
    p       101325;
    T       300;
    U       (1041.572496421631 0 0);
}

boundaryField
{
    inlet
    {
        type        compressible::fixedValue;
        pValue      101325;
        TValue      300;
        UValue      (1041.572496421631 0 0);
    }

    outlet
    {
        type        compressible::pressureOutflow;
        pValue      101325;
    }
}
```

Patch names in `boundaryField` must match the mesh patch names in `constant/polyMesh/boundary`.

The `compressible::` prefix is optional for compressible boundary conditions. For example, `fixedValue` and `compressible::fixedValue` select the same DGFoam compressible boundary condition used by the compressible solver family.

---

## 1. Internal Field

The `internalField` subdictionary provides the primitive reference state used by compressible setup utilities and boundary handling:

| Entry | Type | Required | Meaning |
|---|---|---|---|
| `p` | scalar | yes | pressure |
| `T` | scalar | yes | temperature |
| `U` | vector | yes | velocity |

---

## 2. Common Compressible Entries

All compressible boundary-condition entries require:

| Entry | Type | Required | Meaning |
|---|---|---|---|
| `type` | word | yes | DGFoam boundary-condition type |

## 3. Available Compressible Boundary Conditions

These are the currently available boundary-condition types for `DGCompressibleFoam`:

| Type | Typical patch | Main purpose |
|---|---|---|
| `compressible::fixedValue` | inlet | Fixed primitive state using pressure, temperature, and velocity |
| `compressible::fixedProfile` | patch/wall | Stationary spatial profiles for selected primitive fields |
| `compressible::pressureMachTemperature` | inlet | Fixed pressure, temperature, and Mach-vector state |
| `compressible::pressureOutflow` | outlet | Pressure outlet with subsonic pressure treatment |
| `compressible::RiemannInvariantBC` | outlet/farfield | Characteristic farfield or outlet condition |
| `compressible::zeroGradient` | outlet | Copy interior conservative state to boundary |
| `compressible::slipWall` | wall | Inviscid slip wall |
| `compressible::symmetry` | symmetry | Symmetry boundary |
| `compressible::adiabaticWall` | wall | Viscous wall with adiabatic thermal behavior |
| `compressible::isothermoWall` | wall | Isothermal wall with prescribed temperature and velocity |
| `compressible::USlipTJump` | wall | Viscous wall with prescribed wall temperature and slip/jump models |
| `compressible::machInletKnudsenOutletCoupling` | inlet/outlet pair | Couple inlet Mach/pressure ratio to an outlet pressure or target Knudsen number |
| `compressible::USlipTJump_test` | wall | Experimental slip/jump implementation; inspect its source before use |

### 3.1 `compressible::fixedValue`

Sets a fixed primitive state and converts it to conservative variables.

```text
inlet
{
    type        compressible::fixedValue;
    pValue      101325;
    TValue      300;
    UValue      (1000 0 0);
}
```

| Entry | Type | Required | Meaning |
|---|---|---|---|
| `pValue` | scalar | yes | fixed pressure |
| `TValue` | scalar | yes | fixed temperature |
| `UValue` | vector | yes | fixed velocity |

### 3.2 `compressible::pressureMachTemperature`

Sets pressure, temperature, and Mach vector. The velocity is computed from the local speed of sound.

```text
inlet
{
    type        compressible::pressureMachTemperature;
    pValue      101325;
    TValue      300;
    MachValue   (3 0 0);
}
```

| Entry | Type | Required | Meaning |
|---|---|---|---|
| `pValue` | scalar | yes | fixed pressure |
| `TValue` | scalar | yes | fixed temperature |
| `MachValue` | vector | yes | Mach-number vector |

### 3.3 `compressible::pressureOutflow`

Applies an outlet pressure. For subsonic outflow, the pressure is imposed while velocity information is taken from the interior state.

```text
outlet
{
    type                    compressible::pressureOutflow;
    pValue                  101325;
    subsonicMachThreshold   0.99;
}
```

| Entry | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `pValue` | scalar | yes | none | outlet pressure |
| `subsonicMachThreshold` | scalar | no | `0.99` | Mach threshold used to identify subsonic behavior |

### 3.4 `compressible::RiemannInvariantBC`

Uses a farfield reference state with a Riemann-invariant characteristic treatment. The reference state can be given with either `pInf`, `TInf`, `UInf` or the older aliases `pValue`, `TValue`, `UValue`.

```text
outlet
{
    type        compressible::RiemannInvariantBC;
    pInf        101325;
    TInf        300;
    UInf        (1000 0 0);
}
```

| Entry | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `pInf` or `pValue` | scalar | yes | none | reference pressure |
| `TInf` or `TValue` | scalar | yes | none | reference temperature |
| `UInf` or `UValue` | vector | yes | none | reference velocity |
| `fallbackToZeroGradientIfTangential` | bool | no | `true` | use zero-gradient behavior when the flow is nearly tangential |
| `tangentialAngleTolDeg` | scalar | no | `5.0` | tangential-flow angle tolerance in degrees |
| `tangentialMinSpeed` | scalar | no | `1e-6` | minimum speed for tangential-flow detection |

### 3.5 `compressible::zeroGradient`

Copies the interior conservative state to the boundary ghost state.

```text
outlet
{
    type        compressible::zeroGradient;
}
```

This condition has no additional input entries.

### 3.6 `compressible::slipWall`

Reflects the normal momentum component while preserving tangential motion.

```text
wall
{
    type        compressible::slipWall;
}
```

| Entry | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `weakEnforcement` | bool | no | `false` | enable weak wall enforcement for nearly tangential flow |
| `weakEnforcementTangentialAngleTolDeg` | scalar | no | `5.0` | angle tolerance in degrees |
| `weakEnforcementTangentialMinSpeed` | scalar | no | `1e-6` | minimum speed for weak-enforcement check |

### 3.7 `compressible::symmetry`

Applies symmetry reflection. Use this with mesh patches of type `symmetry`.

```text
symmetryPlane
{
    type        compressible::symmetry;
}
```

| Entry | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `weakEnforcement` | bool | no | `false` | enable weak symmetry enforcement for nearly tangential flow |
| `weakEnforcementTangentialAngleTolDeg` | scalar | no | `5.0` | angle tolerance in degrees |
| `weakEnforcementTangentialMinSpeed` | scalar | no | `1e-6` | minimum speed for weak-enforcement check |

### 3.8 `compressible::adiabaticWall`

Applies a viscous adiabatic wall. Optional velocity slip can be enabled through a slip model.

```text
wall
{
    type            compressible::adiabaticWall;
    weakEnforcement false;
    Uwall           (0 0 0);
}
```

| Entry | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `weakEnforcement` | bool | no | `false` | enable weak wall enforcement |
| `weakEnforcementTangentialAngleTolDeg` | scalar | no | `5.0` | angle tolerance in degrees |
| `weakEnforcementTangentialMinSpeed` | scalar | no | `1e-6` | minimum speed for weak-enforcement check |
| `enableUSlip` | bool | no | `false` | enable velocity-slip model |
| `Uwall` | vector | no | `(0 0 0)` | wall velocity |
| `USlipModel` | word | when `enableUSlip true` | none | velocity-slip model type |
| `USlipCoefficients` | dictionary | no | empty | coefficients for `USlipModel` |

Currently available velocity-slip model:

| Model | Coefficient | Type | Default | Meaning |
|---|---|---|---|---|
| `Maxwell` | `accommodationCoeff` | scalar | `1` | tangential momentum accommodation coefficient, must satisfy `0 < accommodationCoeff <= 2` |
| `Maxwell` | `thermalCreep` | Switch | `true` | include thermal-creep contribution |

Example:

```text
wall
{
    type            compressible::adiabaticWall;
    enableUSlip     true;
    USlipModel      Maxwell;

    USlipCoefficients
    {
        accommodationCoeff  1;
        thermalCreep        true;
    }
}
```

### 3.9 `compressible::isothermoWall`

Applies a viscous wall with prescribed wall temperature and velocity.

```text
wall
{
    type        compressible::isothermoWall;
    TValue      300;
    Uwall       (0 0 0);
}
```

| Entry | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `TValue` | scalar | yes | none | prescribed wall temperature |
| `rampTime` | scalar | no | `0` | non-negative temperature ramp time |
| `weakEnforcement` | bool | no | `false` | enable weak wall enforcement |
| `weakEnforcementTangentialAngleTolDeg` | scalar | no | `5.0` | angle tolerance in degrees |
| `weakEnforcementTangentialMinSpeed` | scalar | no | `1e-6` | minimum speed for weak-enforcement check |
| `Uwall` | vector | no | `(0 0 0)` | wall velocity |

### 3.10 `compressible::USlipTJump`

Applies a viscous wall with prescribed wall temperature, velocity slip and temperature jump. Both models must be specified.

```text
wall
{
    type        compressible::USlipTJump;
    TValue      300;
    Uwall       (0 0 0);
    USlipModel  Maxwell;
    TJumpModel  Smoluchowski;
}
```

| Entry | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `TValue` | scalar | yes | none | prescribed wall temperature |
| `Uwall` | vector | no | `(0 0 0)` | wall velocity |
| `USlipModel` | word | yes | none | velocity-slip model type |
| `USlipCoefficients` | dictionary | no | empty | coefficients for `USlipModel` |
| `TJumpModel` | word | yes | none | temperature-jump model type |
| `TJumpCoefficients` | dictionary | no | empty | coefficients for `TJumpModel` |

Currently available temperature-jump model:

| Model | Coefficient | Type | Default | Meaning |
|---|---|---|---|---|
| `Smoluchowski` | `accommodationCoeff` | scalar | `1` | thermal accommodation coefficient, must satisfy `0 < accommodationCoeff <= 2` |
| `Smoluchowski` | `gamma` | scalar | `1.4` | fallback heat-capacity ratio |
| `Smoluchowski` | `useThermoGamma` | bool | `true` | use gamma from the thermodynamic model when available |

Example:

```text
wall
{
    type            compressible::USlipTJump;
    TValue          300;
    USlipModel      Maxwell;
    TJumpModel      Smoluchowski;

    USlipCoefficients
    {
        accommodationCoeff  1;
        thermalCreep        true;
    }

    TJumpCoefficients
    {
        accommodationCoeff  1;
        gamma               1.4;
        useThermoGamma      true;
    }
}
```

### 3.11 `compressible::fixedProfile`

This model evaluates stationary OpenFOAM `Function1` profiles at physical
boundary Gauss points. Required `direction` is normalized; the spatial
coordinate is `dot(direction, point) - origin`. `fields` selects at least one
of `p`, `T`, and `U`, with a corresponding `pProfile`, `TProfile`, or `UProfile`.
Unselected primitive values come from the interior trace.

```foam
inlet
{
    type        compressible::fixedProfile;
    direction   (0 1 0);
    origin      0;
    fields      (p T U);
    pProfile    constant 101325;
    TProfile    constant 300;
    UProfile    constant (1000 0 0);
}
```

The host caches profile samples in patch-face/Gauss-point order and the GPU
interface uploads them. This is a spatial profile, not a time-dependent inlet
function.

### 3.12 Coupled and experimental conditions

`compressible::machInletKnudsenOutletCoupling` uses inlet/outlet roles, an
inlet Mach number and pressure ratio, and outlet pressure derived from a
prescribed pressure or target Knudsen number. The boundary manager resolves
the paired patches. Its specialized dictionary is defined in
`src/DGMethod/dgBoundaryFields/dgCompressibleBoundaryFields/derived/dgCompressibleMachInletKnudsenOutletCouplingBoundaryField/`.

The manifest also registers the experimental slip/jump implementation in
`dgCompressibleUSlipTJump_test_BoundaryField`. Use the production `USlipTJump`
condition unless the experiment specifically needs the test implementation.

## 4. General Boundary Conditions

DGFoam also includes general boundary fields for non-compressible or auxiliary DG fields. These are not the main physical boundary conditions for `DGCompressibleFoam`, but they may be useful when developing additional equations or auxiliary fields.

| Type | Required entries | Optional entries | Meaning |
|---|---|---|---|
| `generalFixedValue` | `value` | none | fixed value for scalar, vector, or tensor DG field |
| `generalZeroGradient` | none | none | copy interior value |
| `generalSymmetry` | none | none | symmetry behavior |
| `generalInletOutlet` | `inletValue` | `U` default `U` | inlet/outlet switching based on a velocity field |

Example:

```text
somePatch
{
    type        generalInletOutlet;
    inletValue  0;
    U           U;
}
```

---

## 5. Practical Checklist

When preparing `constant/boundaryConditions`:

1. Add `internalField` with `p`, `T`, and `U`.
2. Add one `boundaryField` entry for every physical mesh patch.
3. Make patch names match `constant/polyMesh/boundary`.
4. Use DGFoam boundary-condition types here, not OpenFOAM field-file patch types.
5. Keep OpenFOAM field files in `0/` using `calculated` for mesh patches of type `patch` or `wall`, and `symmetry` for mesh patches of type `symmetry`.

## 6. State interface and CPU/GPU execution

CPU boundary models use runtime selection and the shared
`dgCompressibleBoundaryModelManifest.H`. GPU implementations use static dispatch
from the same manifest and uploaded parameter payloads. Boundary identities
and slip/jump submodel identities are separate model families.

The point interface distinguishes the interior conservative state, ghost
`plus` state and prescribed physical `mid` state. LDG projection consumes the
middle trace on physical boundaries. Convective fluxes use the selected
boundary approach, and diffusive fluxes consume consistent primitive gradients.
The base CPU stage calls equation boundary hooks; the base GPU interface calls
its boundary update before gradient/residual assembly.

Additional transported fields are registered with the conservative context.
Conditions accepting fixed additional data use registered names such as
`rhosValue`; field registration does not itself prescribe a primitive scalar
closure. Processor boundaries use field synchronization, separate from these
physical models. The current GPU mesh interface rejects processor boundaries;
CPU MPI support does not imply GPU MPI support.
