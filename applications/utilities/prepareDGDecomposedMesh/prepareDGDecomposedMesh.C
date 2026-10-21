/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2024 OpenCFD Ltd.
    Copyright (C) 2024-2025 Ha Nam Tran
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

Description
    Preserve undecomposed DG cell reference frames and processor-face
    quadrature on decomposed meshes. Run in serial after decomposePar.

\*---------------------------------------------------------------------------*/

#include "dgFoamBanner.H"
#include "fvCFD.H"
#include "polyMesh.H"
#include "polyBoundaryMeshEntries.H"
#include "OSspecific.H"

// DG libs (must have)
#include "dgGeomMesh.H"
#include "dgField.H"
#include "canonicalCellVertices.H"
#include <limits>



// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    Foam::argList::noBanner();

    argList::noParallel();
    #include "setRootCase.H"
    Foam::printDgFoamBanner(args);
    #include "createTime.H"

    if (runTime.processorCase())
    {
        FatalErrorInFunction
            << "Run prepareDGDecomposedMesh on the undecomposed case, "
            << "not inside a processor directory." << exit(FatalError);
    }

    #include "createMesh.H"

    // ---------------------------------------------------------------------
    // Create DG geometric mesh (global mesh)
    // ---------------------------------------------------------------------

    dgGeomMesh dgMesh(mesh, false);

    Info<< "Creating DG Geometric Mesh with polynomial order "
        << dgMesh.pOrder() << nl << endl;

    // ---------------------------------------------------------------------
    // Detect processor directories
    // ---------------------------------------------------------------------

    fileNameList caseDirs =
        Foam::readDir(runTime.path(), fileName::DIRECTORY);

    DynamicList<label> procIDsDyn;

    for (const fileName& dir : caseDirs)
    {
        if (dir.startsWith("processor"))
        {
            procIDsDyn.append(readLabel(dir.substr(9)));
        }
    }

    List<label> processorIDs(procIDsDyn);
    Foam::sort(processorIDs);

    if (processorIDs.empty())
    {
        FatalErrorInFunction
            << "No processor directories found." << nl
            << "Please run decomposePar before this tool."
            << exit(FatalError);
    }

    Info<< "Detected " << processorIDs.size()
        << " processor directories" << nl << endl;

    // ---------------------------------------------------------------------
    // Loop over processors
    // ---------------------------------------------------------------------

    forAll(processorIDs, pI)
    {
        const label procID = processorIDs[pI];

        Info<< "Processing processor " << procID << nl;

        const fileName polyMeshDir =
            runTime.path()
          / ("processor" + name(procID))
          / "constant/polyMesh";

        // --------------------------------------------------------------
        // Read addressing
        // --------------------------------------------------------------

        IOList<label> faceProcAddressing
        (
            IOobject
            (
                "faceProcAddressing",
                polyMeshDir,
                runTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        );

        IOList<label> cellProcAddressing
        (
            IOobject
            (
                "cellProcAddressing",
                polyMeshDir,
                runTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        );

        IOList<label> pointProcAddressing
        (
            IOobject
            (
                "pointProcAddressing",
                polyMeshDir,
                runTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        );

        const labelListList dgCellVertexLabels = canonicalCellVertices
        (
            mesh,
            cellProcAddressing,
            pointProcAddressing
        );

        // --------------------------------------------------------------
        // Read boundary entries (dictionary-level, includes processor)
        // --------------------------------------------------------------

        IOobject boundaryIO
        (
            "boundary",
            polyMeshDir,
            runTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        );

        polyBoundaryMeshEntries boundaryEntries(boundaryIO);

        // --------------------------------------------------------------
        // Storage for DG face physical Gauss points and Jacobian 2D
        // Index: localProcFaceID
        // Value: physical Gauss points and Jacobian 2D on processor faces
        // --------------------------------------------------------------

        List<List<vector>> dgFacePhysicGauss(faceProcAddressing.size());
        List<List<scalar>> dgFaceJ2D(faceProcAddressing.size());

        // --------------------------------------------------------------
        // Loop over boundary entries and process processor patches
        // --------------------------------------------------------------

        forAll(boundaryEntries, patchI)
        {
            const entry& e = boundaryEntries[patchI];
            const dictionary& dict = e.dict();

            const word patchType(dict.lookup("type"));

            if (patchType != "processor")
            {
                continue;
            }

            const label startFace =
                readLabel(dict.lookup("startFace"));

            const label nFaces =
                readLabel(dict.lookup("nFaces"));

            const label myProc =
                readLabel(dict.lookup("myProcNo"));

            //const label neighbProc =
            //    readLabel(dict.lookup("neighbProcNo"));

            /*
            Info<< "  Processor patch: " << e.keyword() << nl
                << "    myProc      = " << myProc << nl
                << "    neighbProc  = " << neighbProc << nl
                << "    startFace   = " << startFace << nl
                << "    nFaces      = " << nFaces << nl;
            */

            if (myProc != procID)
            {
                FatalErrorInFunction
                    << "Processor ID mismatch: boundary says myProc="
                    << myProc << " but directory is processor"
                    << procID
                    << exit(FatalError);
            }

            // ----------------------------------------------------------
            // Loop faces on this processor patch
            // ----------------------------------------------------------

            for (label i = 0; i < nFaces; ++i)
            {
                const label localProcFaceID = startFace + i;
                // OpenFOAM stores faceProcAddressing with flip/turning
                // addressing, ie +/- (globalFaceID + 1).
                const label globalFaceID =
                    mag(faceProcAddressing[localProcFaceID]) - 1;

                // ------------------------------------------------------
                // Access DG face on global mesh
                // ------------------------------------------------------

                const dgGeomFace* gFace =
                    dgMesh.faces()[globalFaceID];
                
                const List<vector>& physicGauss = gFace->physicGaussPoints();
                const List<scalar>& faceJacobi = gFace->J2D();

                dgFacePhysicGauss[localProcFaceID] = physicGauss;
                dgFaceJ2D[localProcFaceID] = faceJacobi;
            }
        }

        // --------------------------------------------------------------
        // Write DG face connectivity (physical Gauss and Jacobian)
        // --------------------------------------------------------------

        #include "writeFiles.H"
    }

    Info<< nl << "prepareDGDecomposedMesh finished." << nl
        << "Processor DG fields now use the undecomposed cell basis. "
        << "Existing results written with processor-local bases are not "
        << "converted; start from fields expressed in the undecomposed basis."
        << nl;

    return 0;
}


// ************************************************************************* //
