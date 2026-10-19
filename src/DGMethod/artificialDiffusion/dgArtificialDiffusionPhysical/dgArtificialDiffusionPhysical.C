/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2024 OpenCFD Ltd.
    Copyright (C) 2024-2026 Ha Nam Tran
-------------------------------------------------------------------------------
License
    This file is part of DGFoam.

    DGFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    DGFoam is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

File
    dgArtificialDiffusionPhysical.C

Description
    Read Physical/Ducros settings and allocate model-owned diagnostic fields.

\*---------------------------------------------------------------------------*/

#include "dgArtificialDiffusionPhysical.H"
#include "dgThermoConservative.H"
#include "error.H"
#include <cmath>

namespace Foam
{

dgArtificialDiffusionPhysical::dgArtificialDiffusionPhysical
(
    const dgGeomMesh& mesh,
    const dgThermoConservative& thermo,
    const bool deviceOnly
)
:
    mesh_(mesh),
    thermo_(thermo),
    options_
    (
        IOobject
        (
            "dgOptions", mesh.getFvMesh().time().constant(), mesh.getFvMesh(),
            IOobject::READ_IF_PRESENT, IOobject::NO_WRITE, false
        )
    ),
    enabled_(false),
    report_(false)
{
    if (!options_.found("artificialDiffusion")) return;
    const dictionary& dict = options_.subDict("artificialDiffusion");
    enabled_ = dict.lookupOrDefault<bool>("enabled", false)
        && dict.lookupOrDefault<word>("type", "NonSmooth") == "Physical";
    if (!enabled_) return;

    const word sensor = dict.lookupOrDefault<word>("sensor", "Dilatation");
    if (sensor != "Dilatation")
    {
        FatalIOErrorInFunction(dict)
            << "Physical supports sensor Dilatation only; got " << sensor
            << exit(FatalIOError);
    }
    if (thermo_.thermo().type() != "constantCp")
    {
        FatalIOErrorInFunction(dict)
            << "Physical currently requires the constantCp thermo law."
            << exit(FatalIOError);
    }
    coeffs_.mu0 = dict.lookupOrDefault<scalar>("mu0", coeffs_.mu0);
    coeffs_.PrAV = dict.lookupOrDefault<scalar>("PrAV", coeffs_.PrAV);
    coeffs_.ducrosEpsilon = dict.lookupOrDefault<scalar>
        ("ducrosEpsilon", coeffs_.ducrosEpsilon);
    coeffs_.diffusiveCFL = dict.lookupOrDefault<scalar>
        ("diffusiveCFL", coeffs_.diffusiveCFL);
    coeffs_.ducros = dict.lookupOrDefault<bool>("ducros", true);
    report_ = dict.lookupOrDefault<bool>("report", false);
    coeffs_.Cp = thermo_.thermo().calcCp(scalar(0));
    coeffs_.Cv = thermo_.thermo().calcCv(scalar(0));
    if
    (
        !std::isfinite(coeffs_.mu0) || coeffs_.mu0 < 0
     || !std::isfinite(coeffs_.PrAV) || coeffs_.PrAV <= 0
     || !std::isfinite(coeffs_.ducrosEpsilon) || coeffs_.ducrosEpsilon <= 0
     || !std::isfinite(sqr(coeffs_.ducrosEpsilon)) || sqr(coeffs_.ducrosEpsilon) <= 0
     || !std::isfinite(coeffs_.diffusiveCFL) || coeffs_.diffusiveCFL <= 0
     || !std::isfinite(coeffs_.Cp) || coeffs_.Cp <= 0
     || !std::isfinite(coeffs_.Cv) || coeffs_.Cv <= 0
     || !std::isfinite(coeffs_.Cp/coeffs_.PrAV)
    )
    {
        FatalIOErrorInFunction(dict)
            << "Physical needs finite mu0 >= 0 and positive PrAV, "
            << "ducrosEpsilon, diffusiveCFL, Cp, Cv." << exit(FatalIOError);
    }
    // Unsupported options must not silently imply modal sensing or smoothing.
    if (dict.lookupOrDefault<word>("smoothing", "Off") != "Off")
    {
        FatalIOErrorInFunction(dict)
            << "Physical smoothing is not implemented; use smoothing Off."
            << exit(FatalIOError);
    }

    const fvMesh& fv = mesh_.getFvMesh();
    hOverP_.setSize(mesh_.nCells());
    forAll(hOverP_, cellI)
    {
        scalar h = GREAT;
        const labelList& edgeIds = fv.cellEdges()[cellI];
        forAll(edgeIds, edgeI)
        {
            const edge& e = fv.edges()[edgeIds[edgeI]];
            h = min(h, mag(fv.points()[e[1]] - fv.points()[e[0]]));
        }
        if (edgeIds.empty() || !std::isfinite(h) || h <= VSMALL)
        {
            FatalErrorInFunction << "Invalid shortest edge in cell " << cellI
                << abort(FatalError);
        }
        hOverP_[cellI] = h/max(scalar(mesh_.pOrder()), scalar(1));
    }
    // GPU evolution needs only cell results; host Gauss traces are CPU-only.
    if (!deviceOnly)
    {
        muAV_.reset(new dgField<scalar>
        (
            IOobject
            (
                "muPhysicalAVGauss", fv.time().timeName(), fv,
                IOobject::NO_READ, IOobject::NO_WRITE
            ),
            mesh_, false
        ));
        muAV_() = scalar(0);
    }
    viscosity_.reset(new volScalarField
    (
        IOobject
        (
            "muPhysicalAV", fv.time().timeName(), fv,
            IOobject::NO_READ, IOobject::AUTO_WRITE
        ),
        fv, dimensionedScalar("zero", dimDynamicViscosity, 0)
    ));
    sensor_.reset(new volScalarField
    (
        IOobject
        (
            "physicalShockSensor", fv.time().timeName(), fv,
            IOobject::NO_READ, IOobject::AUTO_WRITE
        ),
        fv, dimensionedScalar("zero", dimless, 0)
    ));
    ducros_.reset(new volScalarField
    (
        IOobject
        (
            "physicalDucros", fv.time().timeName(), fv,
            IOobject::NO_READ, IOobject::AUTO_WRITE
        ),
        fv, dimensionedScalar("zero", dimless, 0)
    ));
    Info<< "Physical shock capturing: Dilatation, Ducros=" << coeffs_.ducros
        << ", mu0=" << coeffs_.mu0 << ", PrAV=" << coeffs_.PrAV << nl;
}

} // End namespace Foam

// ************************************************************************* //
