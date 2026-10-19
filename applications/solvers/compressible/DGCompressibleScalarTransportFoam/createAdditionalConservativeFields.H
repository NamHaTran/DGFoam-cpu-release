// Solver-specific conservative extension. The NSF fields are created by
// createNSFConservativeFields.H.
dgField<scalar> rhos
(
    IOobject
    (
        "rhos",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    dgMesh,
    dimDensity,      // dimensions of the mean field only
    true,
    true
);

dgField<vector> SRhos
(
    IOobject
    (
        "SRhos",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    dgMesh,
    true
);
