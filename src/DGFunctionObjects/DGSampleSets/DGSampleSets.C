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

\*---------------------------------------------------------------------------*/

#include "DGSampleSets.H"
#include "dgAffineMapping.H"
#include "dgVtkLagrangeTools.H"
#include "addToRunTimeSelectionTable.H"
#include "Pstream.H"
#include "DynamicList.H"
#include "OSspecific.H"
#include "error.H"

#include <cmath>

namespace Foam
{
namespace dgFunctionObjects
{

namespace
{

/** Include points on cell faces despite roundoff in the volume test. */
bool containsOrTouches
(
    const fvMesh& mesh,
    const dgGeomCell& cell,
    const point& x,
    const label cellI
)
{
    if (mesh.pointInCell(x, cellI, polyMesh::FACE_PLANES))
    {
        return true;
    }

    scalar scale = SMALL;
    for (const point& vertex : cell.points())
    {
        scale = max(scale, mag(vertex - x));
    }
    for (const label faceI : cell.faces())
    {
        const pointHit nearest =
            mesh.faces()[faceI].nearestPoint(x, mesh.points());
        if
        (
            nearest.hit()
         && mag(nearest.rawPoint() - x) <= 1e-9*scale
        )
        {
            return true;
        }
    }
    return false;
}

/** Return false when an inverse mapping fails instead of aborting sampling. */
bool tryMap
(
    const point& x,
    const dgGeomCell& cell,
    vector& eta
)
{
    const bool oldThrowing = FatalError.throwExceptions(true);
    try
    {
        eta = mapXToEta(x, cell.points(), cell.type());
    }
    catch (const error&)
    {
        FatalError.clear();
        FatalError.throwExceptions(oldThrowing);
        return false;
    }
    FatalError.throwExceptions(oldThrowing);
    return true;
}

} // End anonymous namespace

defineTypeNameAndDebug(DGSampleSets, 0);
addToRunTimeSelectionTable(functionObject, DGSampleSets, dictionary);


DGSampleSets::DGSampleSets
(
    const word& name,
    const Time& runTime,
    const dictionary& dict
)
:
    fvMeshFunctionObject(name, runTime, dict),
    search_(mesh_),
    dgMesh_(new dgGeomMesh(mesh_, false)),
    sets_(),
    samples_(),
    localCoords_(),
    gatheredCoords_(),
    outputCoords_(),
    outputIndices_(),
    sorting_(),
    globalIndices_(),
    writers_(),
    fields_(),
    dict_(dict),
    setDicts_(),
    outputPath_
    (
        runTime.globalPath()/functionObject::outputPrefix/name/mesh_.regionName()
    ),
    format_()
{
    outputPath_.clean();
    read(dict);
}


label DGSampleSets::secondCell(const label cellI, const point& x) const
{
    const dgGeomCell& cell = *dgMesh_().cells()[cellI];
    const labelList& faces = cell.faces();
    const labelList& neighbours = cell.neighborCells();

    scalar cellScale = SMALL;
    for (const point& vertex : cell.points())
    {
        cellScale = max(cellScale, mag(vertex - x));
    }

    forAll(faces, localFaceI)
    {
        const label faceI = faces[localFaceI];
        const label neighbour = neighbours[localFaceI];
        if (neighbour < 0)
        {
            continue;
        }

        const pointHit nearest =
            mesh_.faces()[faceI].nearestPoint(x, mesh_.points());

        if
        (
            nearest.hit()
         && mag(nearest.rawPoint() - x) <= 1e-9*cellScale
        )
        {
            return neighbour;
        }
    }
    return -1;
}


void DGSampleSets::buildSamples()
{
    samples_.setSize(sets_.size());
    localCoords_.resize_null(sets_.size());
    gatheredCoords_.resize_null(sets_.size());
    outputCoords_.resize_null(sets_.size());
    outputIndices_.setSize(sets_.size());
    sorting_.setSize(sets_.size());
    globalIndices_.resize_nocopy(sets_.size());

    forAll(sets_, setI)
    {
        const sampledSet& set = sets_[setI];
        DynamicList<Sample> valid;
        DynamicList<point> points;
        DynamicList<scalar> distances;

        forAll(set, pointI)
        {
            const point& x = set[pointI];
            label cellI = set.cells()[pointI];

            if
            (
                cellI < 0 || cellI >= mesh_.nCells()
             || !containsOrTouches
                (
                    mesh_, *dgMesh_().cells()[cellI], x, cellI
                )
            )
            {
                cellI = search_.findCell(x);
            }
            if
            (
                cellI < 0 || cellI >= mesh_.nCells()
             || !containsOrTouches
                (
                    mesh_, *dgMesh_().cells()[cellI], x, cellI
                )
            )
            {
                continue;
            }

            const dgGeomCell& cell = *dgMesh_().cells()[cellI];
            vector eta;
            if (!tryMap(x, cell, eta))
            {
                continue;
            }
            const point mapped = mapEtaToX(eta, cell.points(), cell.type());
            scalar scale = SMALL;
            for (const point& vertex : cell.points())
            {
                scale = max(scale, mag(vertex - x));
            }
            if
            (
                !std::isfinite(eta.x()) || !std::isfinite(eta.y())
             || !std::isfinite(eta.z())
             || mag(mapped - x) > 1e-9*scale
            )
            {
                continue;
            }

            Sample sample;
            sample.location = x;
            sample.firstCell = cellI;
            sample.secondCell = secondCell(cellI, x);
            dgVtkLagrange::computeBasisAt
            (
                cell.type(), eta, dgMesh_().pOrder(), sample.firstBasis
            );

            if (sample.secondCell >= 0)
            {
                const dgGeomCell& other =
                    *dgMesh_().cells()[sample.secondCell];
                vector otherEta;
                if (tryMap(x, other, otherEta))
                {
                    const point otherMapped =
                        mapEtaToX(otherEta, other.points(), other.type());
                    if (mag(otherMapped - x) <= 1e-9*scale)
                    {
                        dgVtkLagrange::computeBasisAt
                        (
                            other.type(), otherEta, dgMesh_().pOrder(),
                            sample.secondBasis
                        );
                    }
                    else
                    {
                        sample.secondCell = -1;
                    }
                }
                else
                {
                    sample.secondCell = -1;
                }
            }

            valid.append(sample);
            points.append(x);
            distances.append(set.distance()[pointI]);
        }

        samples_[setI] = valid;
        localCoords_.set
        (
            setI,
            new coordSet(set.name(), set.axis(), points, distances)
        );
        globalIndices_[setI].reset
        (
            globalIndex::gatherOnly{}, samples_[setI].size()
        );
        gatheredCoords_.set
        (
            setI, localCoords_[setI].gatherSort(sorting_[setI])
        );

        if (Pstream::master())
        {
            const coordSet& gathered = gatheredCoords_[setI];
            DynamicList<point> uniquePoints;
            DynamicList<scalar> uniqueDistances;
            labelList& mapping = outputIndices_[setI];
            mapping.setSize(gathered.size());

            forAll(gathered, sortedI)
            {
                const label procI =
                    globalIndices_[setI].whichProcID(sorting_[setI][sortedI]);
                bool duplicate = false;
                if (sortedI && uniquePoints.size())
                {
                    const label prevProcI = globalIndices_[setI].whichProcID
                    (
                        sorting_[setI][sortedI-1]
                    );
                    const scalar scale = max
                    (
                        SMALL, mag(gathered[sortedI])
                    );
                    duplicate =
                        procI != prevProcI
                     && mag(gathered[sortedI] - uniquePoints.last())
                        <= 1e-10*scale;
                }

                if (!duplicate)
                {
                    uniquePoints.append(gathered[sortedI]);
                    uniqueDistances.append(gathered.distance()[sortedI]);
                }
                mapping[sortedI] = uniquePoints.size() - 1;
            }

            outputCoords_.set
            (
                setI,
                new coordSet
                (
                    gathered.name(), gathered.axis(),
                    uniquePoints, uniqueDistances
                )
            );
            Info<< name() << '/' << set.name() << ": "
                << outputCoords_[setI].size() << " mapped points" << nl;
        }
    }
}


bool DGSampleSets::read(const dictionary& dict)
{
    fvMeshFunctionObject::read(dict);
    if (&dict_ != &dict)
    {
        dict_ = dict;
    }
    fields_ = dict.get<wordList>("fields");
    format_ = dict.get<word>("setFormat");

    sets_.clear();
    writers_.clear();

    const entry* entryPtr = dict.findEntry("sets", keyType::LITERAL);
    if (!entryPtr)
    {
        FatalIOErrorInFunction(dict)
            << "Required 'sets' entry is missing" << exit(FatalIOError);
    }

    DynamicList<dictionary> definitions;
    if (entryPtr->isDict())
    {
        for (const entry& setEntry : entryPtr->dict())
        {
            if (setEntry.isDict())
            {
                definitions.append(setEntry.dict());
                sets_.append
                (
                    sampledSet::New
                    (
                        setEntry.keyword(), mesh_, search_, setEntry.dict()
                    )
                );
            }
        }
    }
    else
    {
        PtrList<sampledSet> input
        (
            entryPtr->stream(),
            sampledSet::iNewCapture(mesh_, search_, definitions)
        );
        sets_.transfer(input);
    }

    setDicts_ = definitions;

    writers_.resize(sets_.size());
    forAll(sets_, setI)
    {
        writers_.set(setI, newSetWriter(setI));
        writers_[setI].useTimeDir(true);
    }

    buildSamples();
    return true;
}


autoPtr<coordSetWriter> DGSampleSets::newSetWriter(const label setI) const
{
    word writerType(format_);
    setDicts_[setI].readIfPresent("setFormat", writerType);
    return coordSetWriter::New
    (
        writerType,
        coordSetWriter::formatOptions
        (
            dict_, setDicts_[setI], writerType
        )
    );
}


bool DGSampleSets::execute()
{
    return true;
}


bool DGSampleSets::writeDerivedField(const word&)
{
    return false;
}


bool DGSampleSets::write()
{
    if (Pstream::master())
    {
        forAll(writers_, setI)
        {
            if (outputCoords_[setI].empty())
            {
                continue;
            }
            coordSetWriter& writer = writers_[setI];
            writer.setCoordinates(outputCoords_[setI]);
            writer.nFields(fields_.size());
            writer.open(outputPath_/sets_[setI].name());
            writer.beginTime(mesh_.time());
        }
    }

    for (const word& fieldName : fields_)
    {
        if
        (
            writeField<scalar>(fieldName)
         || writeField<vector>(fieldName)
         || writeField<sphericalTensor>(fieldName)
         || writeField<symmTensor>(fieldName)
         || writeField<tensor>(fieldName)
         || writeDerivedField(fieldName)
        )
        {
            continue;
        }
        FatalErrorInFunction
            << "Field '" << fieldName
            << "' is missing or is not a DoF-backed dgField"
            << exit(FatalError);
    }

    if (Pstream::master())
    {
        forAll(writers_, setI)
        {
            if (!outputCoords_[setI].empty())
            {
                writers_[setI].endTime();
            }
        }
    }
    return true;
}


void DGSampleSets::updateMesh(const mapPolyMesh&)
{
    search_.correct();
    dgMesh_.reset(new dgGeomMesh(mesh_, false));
    read(dict_);
}


void DGSampleSets::movePoints(const polyMesh&)
{
    search_.correct();
    dgMesh_.reset(new dgGeomMesh(mesh_, false));
    read(dict_);
}

} // End namespace dgFunctionObjects
} // End namespace Foam

