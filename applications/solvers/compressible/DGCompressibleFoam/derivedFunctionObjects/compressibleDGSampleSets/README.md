# Compressible DG sample sets

This function object uses the same `sets`, `setFormat`, `formatOptions`,
`fields`, and write scheduling entries as `DGFoam::sampleSets`.

```foam
functions
{
    stagnationLine
    {
        type            DGFoam::compressible::sampleSets;
        libs            ("libDGCompressibleDerivedFunctionObjects.so");
        writeControl    adjustableRunTime;
        writeInterval   1e-6;
        setFormat       raw;
        fields          (rho rhoU E);

        sets
        {
            line
            {
                type        uniform;
                axis        distance;
                start       (0 0 0);
                end         (0.1 0 0);
                nPoints     100;
            }
        }
    }
}
```

`fields` selects DoF-backed DG objects for the ordinary set output. The
compressible object also looks up `rho`, `rhoU`, `E`, and
`dgThermoConservative` by default and writes reconstructed `p`, `T`, and `U`
to `primitiveFields` in the same output directory and at the same sample
coordinates. Optional `rho`, `rhoU`, `E`, and `thermo` entries override the
registered object names.

With one set, the raw output paths end in `<setName>.xy` and
`primitiveFields.xy`. With multiple sets, the second file uses
`primitiveFields_<setName>.xy` to avoid overwriting another set.
