// Primitive fields are reconstructed from the conservative variables and
// are used to evaluate fluxes and boundary conditions in a more natural form.
Info<< "Create primitive fields\n" << endl;

// The solver owns p, T, and U, but their values are refreshed by the thermo
// model and by stage-update logic after rho/rhoU/E change. These are still
// dgField objects, so they carry high-order Gauss-point data, not only one
// cell-average value per control volume.

dgField<scalar> p
(
    IOobject
    (
        "p",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    dgMesh,
    dimPressure,      // dimensions of the mean field only
    false,           // this field doesn't have DOF
    true,            // this field has mean values field declared inside dgField
    true             // this field has FVM values field declared inside dgField
);

dgField<scalar> T
(
    IOobject
    (
        "T",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    dgMesh,
    dimTemperature,      // dimensions of the mean field only
    false,           // this field doesn't have DOF
    true,            // this field has mean values field declared inside dgField
    true             // this field has FVM values field declared inside dgField
);

dgField<vector> U
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    dgMesh,
    dimVelocity,      // dimensions of the mean field only
    false,           // this field doesn't have DOF
    true,            // this field has mean values field declared inside dgField
    true             // this field has FVM values field declared inside dgField
);

// Primitive gradients are derived Gauss-value fields without DoFs.
dgField<tensor> gradU
(
    IOobject
    (
        "gradU",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    dgMesh,
    false
);

dgField<vector> gradP
(
    IOobject
    (
        "gradP",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    dgMesh,
    false
);

dgField<vector> gradT
(
    IOobject
    (
        "gradT",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    dgMesh,
    false
);

// Primitive values are filled by the thermo reconstruction from rho/rhoU/E.
// Physical boundary ghost states are handled separately by the compressible
// boundary manager, which writes conservative traces and then asks thermo to
// rebuild the matching primitive boundary values.
