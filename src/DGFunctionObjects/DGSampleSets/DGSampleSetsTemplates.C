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
#include "Pstream.H"

namespace Foam
{
namespace dgFunctionObjects
{

namespace
{

template<class Type>
Type evaluateCell
(
    const dgField<Type>& field,
    const label cellI,
    const List<scalar>& basis
)
{
    const cellDof<Type>& modes = field.dof()[cellI];
    if (modes.nDof() != basis.size())
    {
        FatalErrorInFunction
            << "Basis/DoF mismatch for field " << field.name()
            << " in cell " << cellI << exit(FatalError);
    }

    Type value = pTraits<Type>::zero;
    forAll(basis, modeI)
    {
        value += basis[modeI]*modes[modeI];
    }
    return value;
}

} // End anonymous namespace


template<class Type>
Type DGSampleSets::sampleValue
(
    const dgField<Type>& field,
    const Sample& sample
) const
{
    Type value = evaluateCell(field, sample.firstCell, sample.firstBasis);
    if (sample.secondCell >= 0)
    {
        value = 0.5*
        (
            value
          + evaluateCell(field, sample.secondCell, sample.secondBasis)
        );
    }
    return value;
}


template<class Type>
void DGSampleSets::writeValues
(
    const word& fieldName,
    const label setI,
    const Field<Type>& localValues
)
{
    writeValuesTo(fieldName, setI, localValues, &writers_[setI]);
}


template<class Type>
void DGSampleSets::writeValuesTo
(
    const word& fieldName,
    const label setI,
    const Field<Type>& localValues,
    coordSetWriter* writer
) const
{
    Field<Type> values(localValues);
    globalIndices_[setI].gatherInplace(values);
    if (Pstream::master())
    {
        const labelList& order = sorting_[setI];
        const labelList& indices = outputIndices_[setI];
        Field<Type> output(outputCoords_[setI].size(), pTraits<Type>::zero);
        labelList counts(output.size(), 0);

        forAll(order, sortedI)
        {
            const label outputI = indices[sortedI];
            output[outputI] += values[order[sortedI]];
            ++counts[outputI];
        }
        forAll(output, outputI)
        {
            output[outputI] /= counts[outputI];
        }
        if (output.size())
        {
            writer->write(fieldName, output);
        }
    }
}


template<class Type>
bool DGSampleSets::writeField(const word& fieldName)
{
    const dgField<Type>* field = mesh_.cfindObject<dgField<Type>>(fieldName);
    if (!field || !field->hasDof())
    {
        return false;
    }

    forAll(samples_, setI)
    {
        const List<Sample>& setSamples = samples_[setI];
        Field<Type> values(setSamples.size());
        forAll(setSamples, sampleI)
        {
            values[sampleI] = sampleValue(*field, setSamples[sampleI]);
        }

        writeValues(fieldName, setI, values);
    }
    return true;
}

} // End namespace dgFunctionObjects
} // End namespace Foam
