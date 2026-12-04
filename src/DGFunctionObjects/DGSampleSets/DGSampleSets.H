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

Class
    Foam::dgFunctionObjects::DGSampleSets

Description
    Sample DG fields at OpenFOAM sampled-set locations using modal DoFs.

SourceFiles
    DGSampleSets.C
    DGSampleSetsTemplates.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgFunctionObjects_DGSampleSets_H
#define Foam_dgFunctionObjects_DGSampleSets_H

#include "fvMeshFunctionObject.H"
#include "sampledSet.H"
#include "meshSearch.H"
#include "coordSetWriter.H"
#include "dgGeomMesh.H"
#include "globalIndex.H"
#include "dgField.H"

namespace Foam
{
namespace dgFunctionObjects
{

/*---------------------------------------------------------------------------*\
                       Class DGSampleSets Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::dgFunctionObjects::DGSampleSets
 * \brief Evaluate DoF-backed DG fields on OpenFOAM sampled sets.
 *
 * \details The standard sampledSet factory supplies point locations for all
 * registered set types. Invalid locations are discarded before gathering or
 * writing. On internal or processor interfaces, the two DG traces are
 * averaged. A solver-specific function object may derive from this class and
 * use sampleValue() to reconstruct additional quantities.
 */
class DGSampleSets : public functionObjects::fvMeshFunctionObject
{
public:

    /** \brief One valid local sample and its one or two cell traces. */
    struct Sample
    {
        point location;
        label firstCell;
        label secondCell;
        List<scalar> firstBasis;
        List<scalar> secondBasis;
    };

private:

    /** OpenFOAM's point-set search and construction engine. */
    meshSearch search_;

    /** DG cell geometry and polynomial order. */
    autoPtr<dgGeomMesh> dgMesh_;

    /** Original OpenFOAM sets, before invalid points are removed. */
    PtrList<sampledSet> sets_;

    /** Valid local samples for each set. */
    List<List<Sample>> samples_;

    /** Valid local coordinates for each set. */
    PtrList<coordSet> localCoords_;

    /** Coordinates gathered and sorted on the master rank. */
    PtrList<coordSet> gatheredCoords_;

    /** Coordinates that will actually be written, without rank duplicates. */
    PtrList<coordSet> outputCoords_;

    /** Sorted point index to unique output-point index. */
    List<labelList> outputIndices_;

    /** Original global indices in coordinate order. */
    List<labelList> sorting_;

    /** Gather addressing for values. */
    List<globalIndex> globalIndices_;

    /** Output formats, one per set. */
    PtrList<coordSetWriter> writers_;

    /** Requested names of registered DG fields. */
    wordList fields_;

    /** Definition retained for mesh motion and topology changes. */
    dictionary dict_;

    /** Per-set options retained for additional writers in derived objects. */
    List<dictionary> setDicts_;

    /** Output root for this function object. */
    fileName outputPath_;

    /** Writer format inherited by individual sets. */
    word format_;

    /** Find the second local cell sharing a sample point. */
    label secondCell(const label cellI, const point& x) const;

    /** Build valid local samples and gathered coordinates. */
    void buildSamples();

    /** Sample and write one registered field of the requested type. */
    template<class Type>
    bool writeField(const word& fieldName);

protected:

    /** Return the DG mesh for solver-specific derived objects. */
    const dgGeomMesh& dgMesh() const noexcept { return dgMesh_(); }

    /** Return valid samples of one set for solver-specific reconstruction. */
    const List<Sample>& samples(const label setI) const { return samples_[setI]; }

    /** Return the number of configured sample sets. */
    label nSampleSets() const noexcept { return sets_.size(); }

    /** Return the name of one configured sample set. */
    const word& sampleSetName(const label setI) const
    {
        return sets_[setI].name();
    }

    /** Return filtered, gathered coordinates on the master rank. */
    const coordSet& outputCoordinates(const label setI) const
    {
        return outputCoords_[setI];
    }

    /** Return the same output root used by the conservative writer. */
    const fileName& outputPath() const noexcept { return outputPath_; }

    /** Construct another writer with this set's format and options. */
    autoPtr<coordSetWriter> newSetWriter(const label setI) const;

    /** Reconstruct one DG field from its modal DoFs at a valid point. */
    template<class Type>
    Type sampleValue(const dgField<Type>& field, const Sample& sample) const;

    /** Gather and write locally reconstructed values for one set. */
    template<class Type>
    void writeValues
    (
        const word& fieldName,
        const label setI,
        const Field<Type>& localValues
    );

    /** Gather values and send them to an additional master-only writer. */
    template<class Type>
    void writeValuesTo
    (
        const word& fieldName,
        const label setI,
        const Field<Type>& localValues,
        coordSetWriter* writer
    ) const;

    /** Allow a derived solver object to reconstruct additional fields. */
    virtual bool writeDerivedField(const word& fieldName);

public:

    /** Runtime selection name. */
    TypeName("DGFoam::sampleSets");

    /** Construct from a function-object dictionary. */
    DGSampleSets(const word& name, const Time& runTime, const dictionary& dict);

    /** Release sampled sets and writers. */
    virtual ~DGSampleSets() = default;

    /** Re-read set definitions and validate their reference mappings. */
    virtual bool read(const dictionary& dict);

    /** Sampling occurs on write events. */
    virtual bool execute();

    /** Write all requested DoF-backed fields. */
    virtual bool write();

    /** Recreate mappings after a mesh topology change. */
    virtual void updateMesh(const mapPolyMesh&);

    /** Recreate mappings after mesh motion. */
    virtual void movePoints(const polyMesh&);
};

} // End namespace dgFunctionObjects
} // End namespace Foam

#include "DGSampleSetsTemplates.C"

#endif
