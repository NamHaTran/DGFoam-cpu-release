/*
Tutorial note:
- The conservative fields must exist first because they are the solved
  variables and the thermo model looks them up by name from the registry.
- The primitive fields must also exist before thermo construction because
  thermo writes reconstructed p/T/U into those DG fields.
- Once the thermo object is constructed, it can update all primitive and
  transport quantities cell by cell from rho, rhoU, and E.
- A dgField can be thought of as a whole-mesh DG variable; each cell entry is
  a GaussField, and each GaussField contains both cellGaussField and
  faceGaussField data. That layering is what makes local DG algebra compact.
*/

// Create the fields of the base Navier-Stokes-Fourier system.
#include "createNSFConservativeFields.H"
#include "createNSFPrimitiveFields.H"

// Create only the fields introduced by this solver.
#include "createAdditionalConservativeFields.H"
#include "createAdditionalPrimitiveFields.H"

dgConsFieldCtxt consFields(rho, rhoU, E);

dgConsGradFieldCtext consGradFields
(
    SRho,
    SRhoU,
    SE
);

dgPrimFieldCtext primFields(rho, U, T, p);
dgPrimGradFieldCtext primGradFields
(
    gradU,
    gradT,
    gradP
);

// Extend the NSF contexts through their public registration API. Matching
// conservative/gradient and primitive/gradient fields retain the same stable
// context index.
const label rhosFieldId = consFields.registerField(rhos);
consGradFields.registerField(rhosFieldId, SRhos);

const label sFieldId = primFields.registerField(s);
primGradFields.registerField(sFieldId, gradS);

// Thermo reconstruction is separated from the solver loop so that the solver
// can ask for p, T, he-derived properties, a, gamma, etc. without duplicating thermodynamic
// formulas in every include file. In practice, thermo becomes the bridge
// between conservative unknowns and the primitive quantities used in fluxes.
Info<< "Read thermophysical properties\n" << endl;

IOdictionary thermoDict
(
    IOobject
    (
        "thermophysicalProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

// Get thermo type and create dgThermo instance
dictionary thermoType(thermoDict.subDict("dgThermo"));
word dgThermoTypeName(thermoType.lookup("type"));

// The constructor immediately looks up the already-created DG fields and
// initializes thermo-derived quantities on all cells.
autoPtr<dgThermoConservative> thermo =
    dgThermoConservative::New(dgThermoTypeName, thermoDict, dgMesh);

const dgThermoFieldCtext& thermophysicalFields = thermo->fields();
[[maybe_unused]] dgCompressibleStateContext stateFields
{
    consFields,
    consGradFields,
    primFields,
    primGradFields,
    thermophysicalFields
};

// Physical BCs now act directly on ghost conservative states.
IOdictionary BCsDict
(
    IOobject
    (
        "boundaryConditions",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

autoPtr<dgCompressibleBoundaryManager> compressibleBC
(
    new dgCompressibleBoundaryManager
    (
        static_cast<const dictionary&>(BCsDict),
        thermo(),
        dgMesh
    )
);

// Primitive s is always reconstructed from the authoritative conservative
// state, exactly as T is reconstructed from rho/rhoU/E.
forAll(mesh.cells(), cellI)
{
    #include "updatePassiveScalarPrimitive.H"
}

stateFields.conservative.synch();
stateFields.primitive.additionalFields().lookup<scalar>("s").synch();

IOdictionary sTransportProps
(
    IOobject
    (
        "scalarTransportProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

[[maybe_unused]] const scalar sD =
    sTransportProps.get<scalar>("diffusivity");

// Prepare initial mean adapters, including the -dgPostProcess path.
#include "updateMeanFields.H"
