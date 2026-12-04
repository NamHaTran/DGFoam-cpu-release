# Limiters

DGFoam limiters are configured in:

```text
constant/dgOptions
```

The limiter manager reads the `limiters` subdictionary, constructs each limiter in dictionary order, and applies them after conservative-field updates. If the `limiters` subdictionary is absent, no limiter is applied.

A typical compressible case uses:

```text
limiters
{
    ppLimiter
    {
        type        positivityPreserving;
        report      true;
        density     rho;
        momentum    rhoU;
        energy      E;
        tolerance   1e-6;
        writeTheta  true;
        Tmin        200;
        Tmax        15000;
        rhoMin      1e-6;
        rhoMax      1000;
        magUMax     5e3;
    }
}
```

The limiter name, such as `ppLimiter`, is user-defined. The `type` entry selects the runtime limiter implementation.

---

## 1. Available Limiters

These are the currently available runtime limiter types:

| Type | Detector required | Main purpose |
|---|---|---|
| `TVBLimiter` | no | TVB-corrected minmod damping of high-order modal coefficients near shocks |
| `positivityPreserving` | no | Clamp conservative means and apply Zhang-Shu-style high-order positivity limiting |
| `reducedDimensionCorrection` | no | Clear one or two configured Cartesian directions in selected vector/tensor modal fields |

`positivityPreserving` operates directly on every cell and does not require a troubled-cell detector. It always runs the mean-value limiting step first. The high-order modal limiting step is applied only when `pOrder > 0`; for `pOrder 0`, only the cell mean exists.

When `report true` is set on a reporting limiter, DGFoam writes a `limitedCells` volume field: `1` marks modified cells and `0` marks unmodified cells. `reducedDimensionCorrection` never creates, resets or writes this indicator, even if `report true` is supplied.

---

## 2. Common Limiter Entries

| Entry | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `type` | word | yes | none | Limiter runtime type |
| `report` | bool | no | `false` | Write the `limitedCell` indicator field |

Detector-based limiters also use the base entries below, but `positivityPreserving` injects its conservative fields internally.

| Entry | Type | Required by detector-based limiters | Meaning |
|---|---|---|---|
| `fields` | wordList | yes | DG scalar/vector fields to limit |
| `detector` | word | yes | Troubled-cell detector type |
| `<detector>Coeffs` | dictionary | yes | Coefficients for the selected detector, for example `KXRCFCoeffs` |

---

## 3. `TVBLimiter`

`TVBLimiter` applies the TVB-corrected minmod function to face-average jumps. It preserves the cell mean and damps the high-order modal coefficients in cells where the TVB-minmod correction is active. Without a `detector` entry it checks every cell directly; with a detector it only visits detected cells.

```text
limiters
{
    tvbLimiter
    {
        type                 TVBLimiter;
        fields               (rho rhoU E);
        M                    50;
        includeBoundaryFaces true;
        tolerance            1e-10;
        report               true;
    }
}
```

| Entry | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `fields` | wordList | yes | none | DG scalar/vector fields to limit |
| `M` | scalar | no | `50` | TVB constant in the relaxed minmod threshold `M h^2` |
| `includeBoundaryFaces` | bool | no | `true` | Include boundary faces using exterior face states |
| `tolerance` | scalar | no | `1e-10` | Numerical tolerance for jump comparison |
| `detector` | word | no | none | Optional troubled-cell detector used before applying TVB limiting |

For shock calculations a typical sequence is to run `TVBLimiter` before `positivityPreserving`, so oscillatory high-order content is reduced before the positivity limiter enforces density and pressure/temperature bounds.

---

## 4. `positivityPreserving`

`positivityPreserving` always starts by clamping the conservative cell mean if the configured density, velocity, or temperature bounds are violated. When `pOrder > 0`, it also limits high-order modal content so sampled density and thermodynamic energy remain positive.

```text
limiters
{
    ppLimiter
    {
        type        positivityPreserving;
        report      true;
        density     rho;
        momentum    rhoU;
        energy      E;
        tolerance   1e-8;
        rhoMin      1e-8;
        Tmin        1e-8;
        writeTheta  false;
    }
}
```

| Entry | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `density` | word | yes | none | Conservative density DG field, normally `rho` |
| `momentum` | word | yes | none | Conservative momentum DG field, normally `rhoU` |
| `energy` | word | yes | none | Conservative total-energy DG field, normally `E` |
| `tolerance` | scalar | no | `1e-8` | Positive numerical tolerance |
| `rhoMin` | scalar | no | `tolerance` | Minimum allowed density |
| `rhoMax` | scalar | no | `GREAT` | Maximum allowed mean density |
| `magUMax` | scalar | no | `GREAT` | Maximum allowed mean velocity magnitude |
| `Tmin` | scalar | no | `tolerance` | Minimum allowed temperature used for positivity |
| `Tmax` | scalar | no | `GREAT` | Maximum allowed mean temperature |
| `writeTheta` | bool | no | `false` | Write cell-wise `theta1` and `theta2` limiter coefficients |
| `fields` | wordList | no | none | Extra DG fields to scale with `theta2` |

`theta1` is associated with density positivity. `theta2` is associated with thermodynamic-energy positivity. Values near `1` mean little or no high-order limiting; smaller values mean stronger high-order damping. If the mean-value step clamps a cell, both coefficients are set to `0` for that cell.

---

## 5. Available Troubled-Cell Detectors

Troubled-cell detectors are runtime-selectable sensors for limiter workflows that need troubled-cell marking. The currently available detector types are:

| Type | Sensor idea | Typical checked fields |
|---|---|---|
| `KXRCF` | Inflow-face jump sensor | `rho`, `rhoU`, `E` |
| `PerssonPeraire` | Highest-order modal-energy sensor | `rho` |
| `TVBMinmod` | Face-average TVB-minmod jump check | `rho`, `rhoU`, `E` |

Detector dictionaries are named from the detector type. A detector-based limiter dictionary follows this pattern:

```text
someLimiter
{
    type      <detectorBasedLimiter>;
    fields    (rho rhoU E);
    detector  KXRCF;

    KXRCFCoeffs
    {
        checkFields (rho);
        directionField rhoU;
        threshold   1.0;
    }
}
```

---

## 6. Common Detector Entries

All troubled-cell detectors share these entries:

| Entry | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `checkFields` | wordList | yes | none | DG scalar/vector fields checked by the detector |
| `report` | bool | no | `false` | Write the `limitingIndicator` volume field |

Each name in `checkFields` is normally a DG field name. It can also be an alias if the detector dictionary contains an entry with the same name. For example, `checkFields (pressureSensor); pressureSensor p;` checks the field `p`.

When `report true` is set on a detector, `limitingIndicator = 1` marks cells detected as troubled and `0` marks cells not detected as troubled.

---

## 7. `KXRCF`

`KXRCF` detects troubled cells from jumps across inflow faces. The inflow direction is determined from a vector field, normally `rhoU`.

```text
KXRCFCoeffs
{
    checkFields          (rho);
    directionField       rhoU;
    LPRMode              false;
    threshold            1.0;
    includeBoundaryFaces true;
    report               false;
}
```

| Entry | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `checkFields` | wordList | yes | none | Fields used in the jump sensor |
| `directionField` | word | no | `rhoU` | Vector DG field used to classify inflow faces |
| `LPRMode` | bool | no | `false` | Use the LPR-style normalization instead of the original KXRCF normalization |
| `threshold` | scalar | no | `1.0` | Sensor cutoff; smaller values are more aggressive |
| `includeBoundaryFaces` | bool | no | `true` | Include physical boundary faces in the inflow-face integral |
| `report` | bool | no | `false` | Write `limitingIndicator` |

Start with `threshold 1.0`. Decrease it if oscillations are missed, and increase it if smooth regions are over-detected.

---

## 8. `PerssonPeraire`

`PerssonPeraire` compares the energy in the highest-order modal shell with the total modal energy in each cell.

```text
PerssonPeraireCoeffs
{
    checkFields (rho);
    kappa       1.0;
    report      false;
}
```

| Entry | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `checkFields` | wordList | yes | none | Fields used in the modal sensor |
| `s0` | scalar | no | `log10(1/(pOrder + 1)^4)` | Logarithmic activation center |
| `kappa` | scalar | no | `1.0` | Activation-band width in log-sensor space |
| `report` | bool | no | `false` | Write `limitingIndicator` |

This detector is most natural for identifying loss of modal smoothness. It is commonly checked on density first.

---

## 9. `TVBMinmod`

`TVBMinmod` compares face-average jumps with a TVB-relaxed minmod condition.

```text
TVBMinmodCoeffs
{
    checkFields          (rho rhoU E);
    M                    1.0;
    includeBoundaryFaces true;
    report               false;
}
```

| Entry | Type | Required | Default | Meaning |
|---|---|---|---|---|
| `checkFields` | wordList | yes | none | Fields checked by the minmod sensor |
| `M` | scalar | no | `1.0` | TVB relaxation constant in the `M h^2` threshold |
| `includeBoundaryFaces` | bool | no | `true` | Include boundary faces using exterior face states |
| `report` | bool | no | `false` | Write `limitingIndicator` |

Larger `M` values relax the detector and usually reduce limiting in smooth regions. Smaller values make the detector stricter.


## `reducedDimensionCorrection` and auxiliary limiting

The CPU limiter manager provides two independent passes. `correct()` applies
conservative corrections to `fields` in dictionary order. `correctAux()` calls
only models whose internal
`enableLimitAux` flag is true. Existing limiters default to false. The auxiliary
pass runs after all conservative-gradient DoFs have been projected and before
primitive-gradient reconstruction, including gradient updates for adaptive time
stepping. GPU dispatch uses the same phase and field-list separation.

To remove only momentum in the z direction for an Oxy flow:

```foam
enforce2D
{
    type    reducedDimensionCorrection;
    fields  (rhoU);
    obmittedDir (Oz);
    report  false;
}
```

To constrain a flow to Ox and correct the auxiliary gradients:

```foam
enforce1D
{
    type          reducedDimensionCorrection;
    fields        (rhoU);
    obmittedDir  (Oy Oz);
    limitGradient true;
    gradFields    (SRho SRhoU SE);
    report        false;
}
```

`obmittedDir` is required and accepts one or two distinct values from `Ox`,
`Oy`, and `Oz`. Three values, an empty list, duplicates, and unknown values are
errors. One omitted direction gives a 2D subspace; two give a 1D subspace.

`limitGradient` defaults to false and sets `enableLimitAux` internally. When
true, `gradFields` must be non-empty. Supplying `gradFields` while disabling
`limitGradient`, or placing a field in both lists, is an error. Field names are
case-sensitive. Selected fields must be vector or full tensor DG fields with
DoF storage. Additional registered conservative fields and auxiliary gradients
are supported on the GPU through their field-pack slots.

Every mode, including `dof0`, is corrected on every cell, including `pOrder 0`.
Vector correction clears the listed components. Tensor correction clears every
row and column for each listed direction. This tensor rule is intended for
selected gradient fields; a physical stress tensor can have nonzero normal
components in a reduced-dimensional compressible flow. The operation preserves
`E` unless another model changes it. Gauss values are reconstructed from
corrected modes before use.

Place this correction before `positivityPreserving` so positivity is checked
after momentum projection. The mesh, boundary data and initial state should
describe the chosen reduced-dimensional flow. This correction does not remove
modes of scalar fields or impose independence along omitted directions on their
polynomial expansions.
