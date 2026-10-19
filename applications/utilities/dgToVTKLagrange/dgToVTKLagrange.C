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
    along with DGFoam.  If not, see <http://www.gnu.org/licenses/>.

Description
    Export DGFoam modal DG results to native VTK Lagrange VTU/PVTU files.

\*---------------------------------------------------------------------------*/

#include "dgFoamBanner.H"
#include "fvCFD.H"
#include "timeSelector.H"
#include "OSspecific.H"
#include "Pstream.H"

#include "dgCellType.H"
#include "dgField.H"
#include "dgAffineMapping.H"
#include "dgGeomMesh.H"
#include "dgThermoConservative.H"
#include "dgVtkLagrangeTools.H"
#include "basisFunctions.H"

#include <array>
#include <map>
#include <utility>
#include <vector>

namespace Foam
{
namespace
{


#include "dgToVTKLagrangeTypes.H"
#include "dgToVTKLagrangeFieldOps.H"
#include "dgToVTKLagrangeOutput.H"
#include "dgToVTKLagrangeExportVolume.H"
#include "dgToVTKLagrangeExportPatches.H"

} // End anonymous namespace
} // End namespace Foam


using namespace Foam;

/**
 * \brief Program entry point for DG-to-VTK Lagrange export.
 *
 * \details
 * The executable selects requested time directories, rebuilds the DG fields for
 * each time, and delegates the per-time export to `exportTimeStep()`.
 *
 * In serial mode it writes a single `.vtu` file per time. In parallel mode
 * every rank writes one VTU piece and the master rank additionally writes a
 * `.pvtu` manifest that references all rank-local pieces and declares the
 * exported point-data schema. The -NVisu option selects the sampled VTK order.
 */
int main(int argc, char *argv[])
{
    Foam::argList::noBanner();

    timeSelector::addOptions(false, true);

    argList::addNote
    (
        "Export DGFoam modal results to VTK_LAGRANGE VTU/PVTU files."
    );
    argList::addBoolOption
    (
        "no-internal",
        "Do not export volume cells; write only high-order boundary patches"
    );
    argList::addOption
    (
        "patchList",
        "wordList",
        "Boundary patches to export with -no-internal, e.g. \"(inlet wall)\""
    );
    argList::addOption
    (
        "lagrangeLimiterTolerance",
        "scalar",
        "Tolerance used by the internal Lagrange-node positivity limiter "
        "(default: 1e-6)"
    );
    argList::addBoolOption
    (
        "smooth",
        "Read limitedCells and set all high-order rho/rhoU/E DoFs to zero "
        "in marked cells, retaining only DoF0"
    );
    argList::addOption
    (
        "NVisu",
        "order",
        "VTK Lagrange sampling order from 1 to 8 (default: DG order)"
    );

    #include "setRootCase.H"
    Foam::printDgFoamBanner(args);
    #include "createTime.H"
    #include "createMesh.H"

    instantList timeDirs = timeSelector::select0(runTime, args);

    const scalar lagrangeLimiterTolerance =
        args.getOrDefault<scalar>("lagrangeLimiterTolerance", 1.0e-6);
    const bool noInternal = args.found("no-internal");
    const bool hasPatchList = args.found("patchList");
    const wordList patchNames =
        hasPatchList ? args.getList<word>("patchList") : wordList();
    const bool smooth = args.found("smooth");

    if (lagrangeLimiterTolerance <= 0)
    {
        FatalErrorInFunction
            << "Option -lagrangeLimiterTolerance must be positive, but got "
            << lagrangeLimiterTolerance << exit(FatalError);
    }

    if (hasPatchList && !noInternal)
    {
        FatalErrorInFunction
            << "Option -patchList is only valid together with -no-internal."
            << exit(FatalError);
    }

    dgGeomMesh dgMesh(mesh);

    const label visuOrder = args.getOrDefault<label>
    (
        "NVisu",
        dgVtkLagrange::exportOrder(dgMesh.pOrder())
    );

    if (visuOrder < 1 || visuOrder > 8)
    {
        FatalErrorInFunction
            << "Option -NVisu must be between 1 and 8, but got "
            << visuOrder << exit(FatalError);
    }

    Info<< "Create DG geometric mesh with polynomial order "
        << dgMesh.pOrder() << ", VTK sampling order "
        << visuOrder << nl << endl;

    forAll(timeDirs, timeI)
    {
        if (timeDirs[timeI].name() == runTime.constant())
        {
            WarningInFunction
                << "Skipping non-time directory '" << runTime.constant()
                << "'. dgToVTKLagrange requires rho, rhoU, and E in a "
                << "numeric time directory." << nl;
            continue;
        }

        runTime.setTime(timeDirs[timeI], timeI);

        Info<< "Exporting time " << runTime.timeName() << nl;

        {
            dgField<scalar> rho
            (
                IOobject
                (
                    "rho",
                    runTime.timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                ),
                dgMesh,
                true
            );

            dgField<vector> rhoU
            (
                IOobject
                (
                    "rhoU",
                    runTime.timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                ),
                dgMesh,
                true
            );

            dgField<scalar> E
            (
                IOobject
                (
                    "E",
                    runTime.timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                ),
                dgMesh,
                true
            );

            autoPtr<volScalarField> limitedCellsPtr(nullptr);

            if (smooth)
            {
                limitedCellsPtr.reset
                (
                    new volScalarField
                    (
                        IOobject
                        (
                            "limitedCells",
                            runTime.timeName(),
                            mesh,
                            IOobject::MUST_READ,
                            IOobject::NO_WRITE
                        ),
                        mesh
                    )
                );
            }

            dgField<scalar> p
            (
                IOobject
                (
                    "p",
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                dgMesh,
                false
            );

            dgField<scalar> T
            (
                IOobject
                (
                    "T",
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                dgMesh,
                false
            );

            dgField<vector> U
            (
                IOobject
                (
                    "U",
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                dgMesh,
                false
            );

            dgField<vector> SRho
            (
                IOobject
                (
                    "SRho",
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                dgMesh,
                true
            );

            dgField<tensor> SRhoU
            (
                IOobject
                (
                    "SRhoU",
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                dgMesh,
                true
            );

            dgField<vector> SE
            (
                IOobject
                (
                    "SE",
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                dgMesh,
                true
            );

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

            const dictionary& dgThermoDict = thermoDict.subDict("dgThermo");
            const word dgThermoTypeName = dgThermoDict.get<word>("type");

            autoPtr<dgThermoConservative> thermo =
                dgThermoConservative::New(dgThermoTypeName, thermoDict, dgMesh);

            if (noInternal)
            {
                exportPatchOnlyTimeStep
                (
                    runTime,
                    mesh,
                    dgMesh,
                    rho,
                    rhoU,
                    E,
                    thermo(),
                    visuOrder,
                    lagrangeLimiterTolerance,
                    limitedCellsPtr.valid() ? &limitedCellsPtr() : nullptr,
                    patchNames
                );
            }
            else
            {
                exportTimeStep
                (
                    runTime,
                    dgMesh,
                    rho,
                    rhoU,
                    E,
                    thermo(),
                    visuOrder,
                    lagrangeLimiterTolerance,
                    limitedCellsPtr.valid() ? &limitedCellsPtr() : nullptr
                );
            }
        }

        if (!noInternal && Pstream::parRun())
        {
            Pstream::barrier(UPstream::worldComm);

            if (Pstream::master())
            {
                const std::vector<dgVtkLagrange::PointDataSchema> pointData
                {
                    {"rho", 1},
                    {"rhoU", 3},
                    {"E", 1},
                    {"U", 3},
                    {"e", 1},
                    {"p", 1},
                    {"T", 1},
                    {"a", 1}
                };

                ensureOutputDir(runTime);
                dgVtkLagrange::writePvtu
                (
                    pvtuFileName(runTime),
                    runTime.value(),
                    Pstream::nProcs(),
                    "dgToVTKLagrange",
                    pointData
                );
            }

            Pstream::barrier(UPstream::worldComm);
        }

    }

    if (!noInternal && (!Pstream::parRun() || Pstream::master()))
    {
        writePvdManifest(runTime, timeDirs);
    }

    return 0;
}

// ************************************************************************* //
