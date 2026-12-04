# DGSampleSets

`DGSampleSets` evaluates registered `dgField<Type>` objects directly from their
modal DoFs at OpenFOAM `sampledSet` locations. It accepts every set type
registered by `libsampling`, in both dictionary and list `sets` syntax.

```foam
functions
{
    lineSamples
    {
        type            DGFoam::sampleSets;
        libs            ("libDGFunctionObjects.so");
        writeControl    adjustableRunTime;
        writeInterval   1e-6;
        setFormat       raw;
        fields          (rho rhoU E);

        sets
        {
            stagnationLine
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

The field names are DG object names such as `rho`, not volume-mean adapter
names such as `rho_Mean`. A requested object must own DoF storage. The
function object validates the geometry when constructed and after mesh changes.
Unmapped points are omitted from both coordinates and sampled values. Values
on internal faces are arithmetic means of the two cell traces; matching points
on processor interfaces are averaged after gathering.

Solver-specific function objects can inherit `DGSampleSets`, override
`writeDerivedField()`, use `samples()` and `sampleValue()` to reconstruct
additional quantities, and call `writeValues()` on every rank to write them.
The base implementation returns `false` for derived fields.
