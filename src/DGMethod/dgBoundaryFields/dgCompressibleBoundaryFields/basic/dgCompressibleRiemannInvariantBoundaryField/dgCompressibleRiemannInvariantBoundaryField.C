/*---------------------------------------------------------------------------*\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     |
    \\\\  /    A nd           |
     \\\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2024 OpenCFD Ltd.
    Copyright (C) 2024-2025 Ha Nam Tran
-------------------------------------------------------------------------------
License
    This file is part of DGFoam.
\*---------------------------------------------------------------------------*/

#include "dgCompressibleRiemannInvariantBoundaryField.H"
#include "dgThermoConservative.H"
#include "unitConversion.H"

namespace Foam
{

defineTypeNameAndDebug(dgCompressibleRiemannInvariantBoundaryField, 0);
DGF_ADD_TO_RUNTIME_SELECTION_AND_MODEL_ID_TABLE
(
    dgCompressibleBoundaryField,
    dgCompressibleRiemannInvariantBoundaryField,
    dictionary,
    dgCompressibleBoundaryFamily
);

namespace
{

template<class Type>
Type readInfOrValue(const dictionary& dict, const word& infName, const word& valueName)
{
    if (dict.found(infName))
    {
        return dict.get<Type>(infName);
    }

    return dict.get<Type>(valueName);
}

} // End anonymous namespace


dgCompressibleRiemannInvariantBoundaryField::
dgCompressibleRiemannInvariantBoundaryField
(
    const fvPatch& patch,
    const dgGeomMesh& dgMesh,
    const dgThermoConservative& thermo,
    const dictionary& dict
)
:
    dgCompressibleBoundaryField(patch, dgMesh, thermo, dict),
    pInf_(Zero),
    TInf_(Zero),
    UInf_(Zero),
    rhoInf_(Zero),
    gammaInf_(Zero),
    cInf_(Zero),
    sInf_(Zero),
    fallbackToZeroGradientIfTangential_(true),
    tangentialAngleTolDeg_(5.0),
    tangentialMinSpeed_(1e-6)
{
    pInf_ = readInfOrValue<scalar>(dict, "pInf", "pValue");
    TInf_ = readInfOrValue<scalar>(dict, "TInf", "TValue");
    UInf_ = readInfOrValue<vector>(dict, "UInf", "UValue");
    rhoInf_ = thermo_.eos().calcRhoFromPT(pInf_, TInf_);

    const scalar CpInf = thermo_.thermo().calcCp(TInf_);
    const scalar CvInf = thermo_.thermo().calcCv(TInf_);
    gammaInf_ = thermo_.thermo().calcGamma(CpInf, CvInf);
    cInf_ = thermo_.thermo().calcSpeedOfSound(TInf_, gammaInf_);
    fallbackToZeroGradientIfTangential_ = dict.lookupOrDefault<bool>
    (
        "fallbackToZeroGradientIfTangential",
        true
    );
    tangentialAngleTolDeg_ = dict.lookupOrDefault<scalar>
    (
        "tangentialAngleTolDeg",
        5.0
    );
    tangentialMinSpeed_ = dict.lookupOrDefault<scalar>
    (
        "tangentialMinSpeed",
        1e-6
    );
    tangentialAngleTolDeg_ =
        min(max(tangentialAngleTolDeg_, scalar(0)), scalar(90));
    tangentialMinSpeed_ = max(tangentialMinSpeed_, scalar(0));
    sInf_ = pInf_/pow(rhoInf_, gammaInf_);
}

#include "compressibleRiemannInvariantUpdateConservativeFieldStatesI.H"

void dgCompressibleRiemannInvariantBoundaryField::checkPatchType() const
{
    if (this->patch_.type() != "patch")
    {
        FatalErrorInFunction
            << "Boundary condition " << this->type() << " can only "
            << "be applied to patch type:\n"
            << "    patch\n"
            << "but patch " << this->patch_.name()
            << " is of type " << this->patch_.type() << nl
            << exit(FatalError);
    }
}

} // End namespace Foam

// ************************************************************************* //
