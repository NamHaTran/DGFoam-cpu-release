# Field Files

This page explains the field files used in a DGFoam case. The examples use the `forwardStep` tutorial for `DGCompressibleFoam`.

DGFoam keeps the OpenFOAM field-file format, but the main unknowns are stored as DG conservative variables and degrees of freedom (DoFs). In these files, OpenFOAM field syntax is mainly used as a convenient read/write container for DGFoam data.

---

## 1. Initial Fields

Initial fields are stored in the initial time directory, usually:

```text
0/
```

For `DGCompressibleFoam`, the required initial fields are:

```text
0/
|-- rho_dof0
|-- rhoU_dof0
`-- E_dof0
```

These are the conservative variables solved by the density-based compressible solver.

| File | Field type | Meaning |
|---|---|---|
| `rho_dof0` | scalar | density |
| `rhoU_dof0` | vector | momentum |
| `E_dof0` | scalar | total energy per unit volume |

The `_dof0` suffix identifies the zeroth modal DG coefficient. Spatial means are exported separately as `<field>_Mean`: DoF-backed fields use their zeroth coefficient, while Gauss-only fields use volume quadrature. For a uniform initial state, only `_dof0` is needed at time `0`.

For higher-order polynomial solutions, additional DoF fields may appear in output directories:

```text
rho_dof1
rho_dof2
rho_dof3
rhoU_dof1
E_dof1
```

These are normally written by the solver and do not need to be created manually for a uniform initial condition.

---

## 2. Field File Format

Each field file follows the standard OpenFOAM structure:

```text
FoamFile
{
    version     2.0;
    format      ascii;
    class       volScalarField;
    location    "0";
    object      rho_dof0;
}

dimensions      [0 0 0 0 0 0 0];
internalField   uniform 1.176818989939;

boundaryField
{
    inlet
    {
        type    calculated;
        value   uniform 1.176818989939;
    }
}
```

The important parts are:

| Entry | Purpose |
|---|---|
| `class` | OpenFOAM field class, such as `volScalarField` or `volVectorField` |
| `object` | field name; this must match the file name |
| `dimensions` | OpenFOAM dimensions entry; DGFoam field files should normally use `[0 0 0 0 0 0 0]` |
| `internalField` | value inside the computational domain |
| `boundaryField` | values or OpenFOAM patch handling for each boundary |

DGFoam does not use these OpenFOAM field files to enforce dimensional analysis for the DG unknowns. They are used to read and write data through OpenFOAM infrastructure, so the field files should normally keep:

```text
dimensions      [0 0 0 0 0 0 0];
```

For vector fields, use `volVectorField` and vector values:

```text
FoamFile
{
    class       volVectorField;
    object      rhoU_dof0;
}

internalField   uniform (1225.742293187104 0 0);
```

---

## 3. Conservative And Primitive Variables

`DGCompressibleFoam` advances conservative variables:

```text
rho
rhoU
E
```

The primitive variables are reconstructed from them:

```text
U
p
T
```

In a prepared input case, the conservative initial fields live in `0/`, while the primitive initial and boundary states are usually provided in:

```text
constant/boundaryConditions
```

For example, `forwardStep` defines:

```text
internalField
{
    p       101325;
    T       300;
    U       (1041.572496421631 0 0);
}
```

The conservative fields in `0/` should be consistent with this primitive state and with the thermodynamic model in:

```text
constant/thermophysicalProperties
```

For an ideal-gas conservative setup, this means:

| Conservative field | Should be consistent with |
|---|---|
| `rho_dof0` | pressure, temperature, gas constant |
| `rhoU_dof0` | density and velocity |
| `E_dof0` | internal energy and kinetic energy |

---

## 4. Boundary Field Entries

The boundary entries in `0/*_dof0` files are OpenFOAM patch-field entries used for data storage. If a patch has mesh type `patch` or `wall` in `constant/polyMesh/boundary`, set the corresponding entry in the DGFoam field file to `calculated`.

In the `forwardStep` initial fields, patches such as `inlet`, `outlet`, and `obstacle` use `calculated`:

```text
boundaryField
{
    inlet
    {
        type    calculated;
        value   uniform 1.176818989939;
    }
}
```

Mesh patches whose type is `symmetry` should use `symmetry` in the field files:

```text
boundaryField
{
    bottom
    {
        type    symmetry;
    }
}
```

The physical compressible-flow boundary condition is set separately in:

```text
constant/boundaryConditions
```

For example:

```text
boundaryField
{
    inlet
    {
        type        compressible::fixedValue;
        pValue      101325;
        TValue      300;
        UValue      (1041.572496421631 0 0);
    }

    obstacle
    {
        type        compressible::slipWall;
    }
}
```

The patch names must be identical in:

- `constant/polyMesh/boundary`
- `constant/boundaryConditions`
- each field file in `0/`

The field-file patch type is therefore not the physical DGFoam boundary condition for `patch` and `wall` boundaries. For those boundaries, use `calculated` in the field file and set the actual DGFoam boundary behavior in `constant/boundaryConditions`.

DGFoam also provides the `generateDGInitialFields` utility to create the `0/` directory from `constant/boundaryConditions`. At present, this utility is compatible with `DGCompressibleFoam`.

---

## 5. Written Output Fields

After the solver runs, output time directories may contain more fields than the initial `0/` directory. For example, `forwardStep` writes fields such as:

```text
rho
rhoU
E
U
p
T
rho_dof0
rho_dof1
rhoU_dof0
rhoU_dof1
E_dof0
E_dof1
limitedCell
theta1
theta2
muAV
```

These fields can be grouped as:

| Field group | Examples | Meaning |
|---|---|---|
| Conservative fields | `rho`, `rhoU`, `E` | reconstructed or cell-level conservative state |
| Conservative DoFs | `rho_dof0`, `rhoU_dof1`, `E_dof2` | DG coefficients |
| Primitive fields | `U`, `p`, `T` | velocity, pressure, temperature |
| Mean adapters | `rho_Mean`, `rhoU_Mean`, `E_Mean`, `U_Mean`, `p_Mean`, `T_Mean` | spatial cell averages with physical dimensions for OpenFOAM function objects |
| Limiter diagnostics | `limitedCell`, `theta1`, `theta2` | limiter activity and limiting factors |
| Artificial diffusion | `muAV`, `muAV_dof0` | NonSmooth diffusivity, if enabled or written |
| Physical shock capturing | `muPhysicalAV`, `physicalShockSensor`, `physicalDucros` | cell viscosity/sensor/filter diagnostics; no modal DoF files |

The exact output depends on the solver, polynomial order, limiter settings, artificial-diffusion settings, and write options.

---

## 6. Processor Field Files

For parallel runs, `decomposePar` creates processor directories:

```text
processor0/
processor1/
processor2/
processor3/
```

Each processor directory contains its own local time directories and field files:

```text
processor0/
|-- 0/
|   |-- rho_dof0
|   |-- rhoU_dof0
|   `-- E_dof0
`-- 0.0001/
    |-- rho
    |-- U
    |-- p
    `-- ...
```

These files are generated from the original case. Do not edit processor fields as the primary case setup. Edit the original `0/`, `constant/`, and `system/` files, then decompose the case again if needed.

---

## 7. Practical Checklist

When preparing field files for a new case:

1. Create the conservative initial fields required by the solver.
2. Make sure each file name matches its `FoamFile.object`.
3. Use `volScalarField` for scalar fields and `volVectorField` for vector fields.
4. Set `dimensions` to `[0 0 0 0 0 0 0]` unless a specific workflow requires otherwise.
5. Keep patch names consistent with the mesh boundary file.
6. Use `calculated` in field files for mesh patches whose type is `patch` or `wall`.
7. Use `symmetry` for symmetry patches in both the mesh and field files.
8. Check that conservative initial values match the primitive state in `constant/boundaryConditions`.
9. Treat higher-order DoF fields, primitive fields, limiter fields, and processor fields as generated output unless the case specifically requires non-uniform high-order initial data.
