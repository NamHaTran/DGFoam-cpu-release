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

\*---------------------------------------------------------------------------*/

#include "reducedDimensionCorrection.H"
#include "addToRunTimeSelectionTable.H"
#include "error.H"

#include <initializer_list>

namespace Foam
{

defineTypeNameAndDebug(reducedDimensionCorrection, 0);
DGF_REGISTER_MODEL(dgLimiter, reducedDimensionCorrection, dictionary);

namespace
{
void project(vector& value, const label omittedMask)
{
    for (label dir = 0; dir < 3; ++dir)
    {
        if (omittedMask & (1 << dir)) value[dir] = 0;
    }
}

void project(tensor& value, const label omittedMask)
{
    for (label row = 0; row < 3; ++row)
    {
        for (label col = 0; col < 3; ++col)
        {
            if ((omittedMask & (1 << row)) || (omittedMask & (1 << col)))
            {
                value[row*3 + col] = 0;
            }
        }
    }
}

template<class Type>
void projectField
(
    dgField<Type>& field,
    const dgGeomMesh& mesh,
    const label omittedMask
)
{
    for (label cellI = 0; cellI < mesh.nCells(); ++cellI)
    {
        auto& modes = field.dof()[cellI].dof();
        forAll(modes, modeI)
        {
            project(modes[modeI], omittedMask);
        }
        field.updateCellDof(cellI);
    }
    // All local modes must be final before neighbour traces are reconstructed.
    for (label cellI = 0; cellI < mesh.nCells(); ++cellI)
    {
        field.interpolateFromDof(cellI);
    }
    field.synch();
}
}


reducedDimensionCorrection::reducedDimensionCorrection
(
    const dictionary& dict,
    const dgGeomMesh& mesh
)
:
    dgLimiter(dict, mesh, true, false),
    omittedMask_(0)
{
    readControls();
}


void reducedDimensionCorrection::readControls()
{
    const wordList directions = dict_.get<wordList>("obmittedDir");
    if (directions.empty() || directions.size() > 2)
    {
        FatalIOErrorInFunction(dict_)
            << "obmittedDir must contain one or two directions; "
            << "at most two are accepted." << exit(FatalIOError);
    }
    omittedMask_ = 0;
    for (const word& direction : directions)
    {
        label axis = -1;
        if (direction == "Ox") axis = 0;
        else if (direction == "Oy") axis = 1;
        else if (direction == "Oz") axis = 2;
        if (axis < 0 || (omittedMask_ & (1 << axis)))
        {
            FatalIOErrorInFunction(dict_)
                << "Invalid or repeated direction '" << direction
                << "' in obmittedDir. Use distinct Ox, Oy, or Oz values."
                << exit(FatalIOError);
        }
        omittedMask_ |= 1 << axis;
    }
    if (hasDetector())
    {
        FatalIOErrorInFunction(dict_)
            << "reducedDimensionCorrection operates on every cell and does not use a detector."
            << exit(FatalIOError);
    }
    enableLimitAux_ = dict_.lookupOrDefault<bool>("limitGradient", false);
    auxiliaryFields_.clear();
    if (enableLimitAux_)
    {
        auxiliaryFields_ = resolveFields("gradFields", true);
    }
    else if (dict_.found("gradFields"))
    {
        FatalIOErrorInFunction(dict_)
            << "gradFields requires limitGradient true." << exit(FatalIOError);
    }
    for (const auto* fields : {&limitedFields_, &auxiliaryFields_})
    {
        forAll((*fields), i)
        {
            const limitedField& field = (*fields)[i];
            const bool hasDof = field.vectorFieldPtr
              ? field.vectorFieldPtr->hasDof()
              : field.tensorFieldPtr && field.tensorFieldPtr->hasDof();
            if (!hasDof)
            {
                FatalIOErrorInFunction(dict_)
                    << "reducedDimensionCorrection requires vector/tensor fields with DoFs; "
                    << "invalid field '" << field.fieldName << "'."
                    << exit(FatalIOError);
            }
            if (fields == &auxiliaryFields_)
            {
                forAll(limitedFields_, j)
                {
                    if (field.fieldName == limitedFields_[j].fieldName)
                    {
                        FatalIOErrorInFunction(dict_)
                            << "Field '" << field.fieldName
                            << "' occurs in both fields and gradFields."
                            << exit(FatalIOError);
                    }
                }
            }
        }
    }
}


void reducedDimensionCorrection::read(const dictionary& dict)
{
    dgLimiter::read(dict);
    readControls();
}


void reducedDimensionCorrection::projectFields(const List<limitedField>& fields)
{
    forAll(fields, i)
    {
        const limitedField& field = fields[i];
        if (field.vectorFieldPtr)
        {
            projectField(*field.vectorFieldPtr, mesh_, omittedMask_);
        }
        else
        {
            projectField(*field.tensorFieldPtr, mesh_, omittedMask_);
        }
    }
}


void reducedDimensionCorrection::correct()
{
    limit();
}


void reducedDimensionCorrection::limit()
{
    projectFields(limitedFields_);
}


void reducedDimensionCorrection::limitAux()
{
    if (enableLimitAux_)
    {
        projectFields(auxiliaryFields_);
    }
}


void reducedDimensionCorrection::limitField(dgField<scalar>&, const label)
{}


void reducedDimensionCorrection::limitField(dgField<vector>& field, const label cellID)
{
    auto& modes = field.dof()[cellID].dof();
    forAll(modes, modeI)
    {
        project(modes[modeI], omittedMask_);
    }
}

} // End namespace Foam

// ************************************************************************* //
