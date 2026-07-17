// Solver-specific primitive extension. The NSF fields are created by
// createNSFPrimitiveFields.H.
dgField<scalar> s
(
    IOobject
    (
        "s",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    dgMesh,
    false,
    true
);

dgField<vector> gradS
(
    IOobject
    (
        "gradS",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    dgMesh,
    false
);
