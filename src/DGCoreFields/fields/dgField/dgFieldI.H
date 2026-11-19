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

Class
    Foam::dgField

Description
    Inline implementations for Foam::dgField.

SourceFiles
    dgFieldI.H

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgFieldI_H
#define Foam_dgFieldI_H

#include "dgField.H"
#include "IOstreams.H"
#include "Jacobian.H"
#include "dgProcessorBoundaryManager.H"

namespace Foam
{

// * * * * * * * * * Constructors  * * * * * * * * * //

template<class Type>
dgField<Type>::dgField
(
    const IOobject& io,
    const dgGeomMesh& mesh,
    bool hasDof,
    bool declareMeanField,
    bool /*declareFVMField*/,
    bool allocateGauss
)
:
    dgField(io, mesh, dimless, hasDof, declareMeanField, false, allocateGauss)
{}

template<class Type>
dgField<Type>::dgField
(
    const IOobject& io,
    const dgGeomMesh& mesh,
    const dimensionSet& meanDimensions,
    bool hasDof,
    bool declareMeanField,
    bool /*declareFVMField*/,
    bool allocateGauss
)
:
    regIOobject(io),
    mesh_(mesh),
    hasDof_(hasDof),
    dofPtr_(nullptr),
    gaussFields_(),
    declareMeanField_(declareMeanField),
    meanFieldPtr_(nullptr),
    meanDimensions_(meanDimensions),
    /*
    declareFVMField_(declareFVMField),
    FVMFieldPtr_(nullptr),
    */
    procSyncPtr_(nullptr)
{
    if (!allocateGauss && (!hasDof || declareMeanField))
    {
        FatalErrorInFunction
            << "DoF-only fields require DoFs and no persistent mean adapter"
            << abort(FatalError);
    }
    const label nCells = mesh_.nCells();
    gaussFields_.setSize(nCells);

    if (hasDof)
    {
        // Create DOF container
        dofPtr_.reset
        (
            new dofField<Type>
            (
                io.name(),
                io.instance(),
                io.readOpt(),
                io.writeOpt(),
                mesh
            )
        );

        // Interpolate DOF → Gauss values
        for (label cellI = 0; cellI < nCells; ++cellI)
        {
            bool keepGauss = allocateGauss;
            if (!keepGauss)
            {
                const auto& faces = mesh_.cells()[cellI]->faces();
                forAll(faces, faceI)
                {
                    keepGauss = keepGauss
                        || mesh_.faces()[faces[faceI]]->isProcessorPatch();
                }
            }
            if (keepGauss)
            {
                gaussFields_[cellI] = GaussField<Type>(dofPtr_, cellI, &mesh_);
                gaussFields_[cellI].interpolateFromDof();
            }
        }

        //Info<< "dgField<" << pTraits<Type>::typeName
        //    << ">: constructed conservative field " << io.name()
        //    << " with " << nCells << " cells." << nl;
    }
    else
    {
        // Primary field: allocate Gauss structure only
        for (label cellI = 0; cellI < nCells; ++cellI)
        {
            gaussFields_[cellI] = GaussField<Type>(cellI, &mesh_);
        }

        //Info<< "dgField<" << pTraits<Type>::typeName
        //    << ">: constructed primary field " << io.name()
        //    << " (no DOF)." << nl;
    }

    if (declareMeanField_)
    {
        meanFieldPtr_.reset
        (
            new GeometricField<Type, fvPatchField, volMesh>
            (
                IOobject
                (
                    meanFieldName(),
                    io.instance(),
                    mesh_.getFvMesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh_.getFvMesh(),
                dimensioned<Type>("zero", meanDimensions_, pTraits<Type>::zero)
            )
        );

        if (hasDof_)
        {
            updateMeanField();
        }
    }

    /*
    if (declareFVMField_)
    {
        FVMFieldPtr_.reset
        (
            new GeometricField<Type, fvPatchField, volMesh>
            (
                IOobject
                (
                    io.name() + "_FVM",
                    io.instance(),
                    mesh_.getFvMesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh_.getFvMesh(),
                dimensioned<Type>("zero", dimless, pTraits<Type>::zero)
            )
        );

        if (hasDof_)
        {
            updateFVMField();
        }
    }
    */
}

// * * * * * * * * * Member Functions  * * * * * * * * //

template<class Type>
tmp<GaussField<Type>> dgField<Type>::gaussField(const label cellI) const
{
    if (hasGaussStorage(cellI))
    {
        return tmp<GaussField<Type>>(gaussFields_[cellI]);
    }
    if (!hasDof())
    {
        FatalErrorInFunction
            << "No DoF or Gauss storage for field " << name()
            << abort(FatalError);
    }
    tmp<GaussField<Type>> values
    (
        new GaussField<Type>(dofPtr_, cellI, &mesh_)
    );
    values.ref().interpolateFromDof();
    return values;
}

template<class Type>
void dgField<Type>::synch()
{
    if (!procSyncPtr_.valid())
    {
        procSyncPtr_.reset(new dgProcessorBoundaryManager<Type>(mesh_));
    }

    procSyncPtr_().update(*this);
}

template<class Type>
tmp<GeometricField<Type, fvPatchField, volMesh>>
dgField<Type>::cellAverageVolField() const
{
    tmp<GeometricField<Type, fvPatchField, volMesh>> tAvgField
    (
        new GeometricField<Type, fvPatchField, volMesh>
        (
            IOobject
            (
                this->name(),
                this->instance(),
                mesh_.getFvMesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            mesh_.getFvMesh(),
            dimensioned<Type>("zero", meanDimensions_, pTraits<Type>::zero)
        )
    );

    updateMeanField(tAvgField.ref());

    return tAvgField;
}

template<class Type>
Type dgField<Type>::mean(const label cellI) const
{
    if (cellI < 0 || cellI >= gaussFields_.size())
    {
        FatalErrorInFunction
            << "Cell index " << cellI << " is out of range [0, "
            << gaussFields_.size() - 1 << "] for field " << this->name()
            << abort(FatalError);
    }

    if (dofPtr_)
    {
        return (*dofPtr_)[cellI].dof()[0];
    }

    const dgGeomCell& cell = *mesh_.cells()[cellI];
    const cellGaussField<Type>& cellField =
        gaussFields_[cellI].cellField();
    const List<scalar>& weights = cell.weights();
    const List<scalar>& J3D = cell.J3D();

    Type integral = pTraits<Type>::zero;
    scalar totalWeight = 0.0;

    forAll(weights, gpI)
    {
        const scalar quadWeight = weights[gpI]*J3D[gpI];
        integral += cellField[gpI]*quadWeight;
        totalWeight += quadWeight;
    }

    if (mag(totalWeight) <= SMALL)
    {
        FatalErrorInFunction
            << "Non-positive quadrature weight while calculating mean of "
            << "field " << this->name() << " in cell " << cellI << nl
            << abort(FatalError);
    }

    return integral/totalWeight;
}


template<class Type>
void dgField<Type>::updateMeanField
(
    GeometricField<Type, fvPatchField, volMesh>& avgField
) const
{
    forAll(gaussFields_, cellI)
    {
        updateMeanFieldCell(avgField, cellI);
    }
}

template<class Type>
void dgField<Type>::updateMeanFieldCell
(
    GeometricField<Type, fvPatchField, volMesh>& avgField,
    const label cellI
) const
{
    if (cellI < 0 || cellI >= gaussFields_.size())
    {
        FatalErrorInFunction
            << "Cell index " << cellI << " is out of range [0, "
            << gaussFields_.size() - 1 << "] for field " << this->name()
            << abort(FatalError);
    }

    const dgGeomCell& cell = *mesh_.cells()[cellI];
    const cellGaussField<Type>& cellField = gaussFields_[cellI].cellField();
    const List<scalar>& weights = cell.weights();
    const List<scalar>& J3D = cell.J3D();

    Type integral = pTraits<Type>::zero;
    scalar totalWeight = 0.0;

    forAll(weights, gpI)
    {
        // J3D is det(dX/deta), including collapsed-coordinate factors.
        const scalar quadWeight = weights[gpI]*J3D[gpI];
        integral += cellField[gpI]*quadWeight;
        totalWeight += quadWeight;
    }

    if (mag(totalWeight) <= SMALL)
    {
        FatalErrorInFunction
            << "Non-positive quadrature weight while writing averaged field "
            << this->name() << " in cell " << cellI << nl
            << abort(FatalError);
    }

    avgField[cellI] = integral/totalWeight;

    const faceGaussField<Type>& faceField = gaussFields_[cellI].faceField();

    for (label localFaceI = 0; localFaceI < faceField.nFaces(); ++localFaceI)
    {
        if (!faceField.isBoundary(localFaceI))
        {
            continue;
        }

        const label patchI = faceField.getOwnerPatchID(localFaceI);
        const label patchFaceI = mesh_.getLocalFaceID
        (
            faceField.globalFaceID(localFaceI),
            patchI
        );

        if (faceField.isProcessorPatch(localFaceI))
        {
            // Export the local owner-cell mean on processor boundary faces.
            avgField.boundaryFieldRef()[patchI][patchFaceI] = avgField[cellI];
            continue;
        }

        const dgGeomFace& face = *faceField.faces()[localFaceI];
        const List<scalar>& faceWeights = face.weights();
        const List<scalar>& J2D = face.J2D();
        Type faceIntegral = pTraits<Type>::zero;
        scalar totalFaceWeight = 0.0;

        forAll(faceWeights, gaussI)
        {
            const scalar quadWeight = faceWeights[gaussI]*J2D[gaussI];
            faceIntegral +=
                faceField.midValueOnFace(localFaceI, gaussI)*quadWeight;
            totalFaceWeight += quadWeight;
        }

        if (mag(totalFaceWeight) <= SMALL)
        {
            FatalErrorInFunction
                << "Non-positive face quadrature weight while writing "
                << "averaged field " << this->name() << " on face "
                << faceField.globalFaceID(localFaceI) << nl
                << abort(FatalError);
        }

        avgField.boundaryFieldRef()[patchI][patchFaceI] =
            faceIntegral/totalFaceWeight;
    }
}

/*
template<class Type>
void dgField<Type>::updateFVMField() const
{
    if (!FVMFieldPtr_.valid())
    {
        FatalErrorInFunction
            << "Field " << this->name()
            << " was not constructed with a persistent FVM volField"
            << abort(FatalError);
    }

    GeometricField<Type, fvPatchField, volMesh>& FVMField = FVMFieldPtr_();

    forAll(gaussFields_, cellI)
    {
        const GaussField<Type>& gaussField = gaussFields_[cellI];
        const faceGaussField<Type>& faceField = gaussField.faceField();

        FVMField[cellI] = gaussField.cellField().centreValue();

        for (label localFaceI = 0; localFaceI < faceField.nFaces(); ++localFaceI)
        {
            if (!faceField.isBoundary(localFaceI))
            {
                continue;
            }

            const label patchI = faceField.getOwnerPatchID(localFaceI);
            const label patchFaceI = mesh_.getLocalFaceID
            (
                faceField.globalFaceID(localFaceI),
                patchI
            );

            if (faceField.isProcessorPatch(localFaceI))
            {
                FVMField.boundaryFieldRef()[patchI][patchFaceI] = scalar(0.5)*
                (
                    faceField.centrePlusValue(localFaceI)
                  + faceField.centreMinusValue(localFaceI)
                );
            }
            else
            {
                Type faceValue = pTraits<Type>::zero;
                const label nFaceGauss = faceField.nGaussPerFace();

                for (label gaussI = 0; gaussI < nFaceGauss; ++gaussI)
                {
                    faceValue += faceField.midValueOnFace(localFaceI, gaussI);
                }

                FVMField.boundaryFieldRef()[patchI][patchFaceI] =
                    faceValue/scalar(nFaceGauss);
            }
        }
    }
}
*/

template<class Type>
void dgField<Type>::syncMeanField() const
{
    if (meanFieldPtr_.valid())
    {
        updateMeanField();
        // Preserve the physical face averages; only coupled patches evaluate.
        meanFieldPtr_().boundaryFieldRef().template evaluateCoupled<void>();
    }
}

template<class Type>
void dgField<Type>::syncMeanFields(const objectRegistry& registry)
{
    const wordList names(registry.sortedNames<dgField<Type>>());
    for (const word& fieldName : names)
    {
        registry.lookupObject<dgField<Type>>(fieldName).syncMeanField();
    }
}

template<class Type>
void dgField<Type>::updateMeanField() const
{
    if (!meanFieldPtr_.valid())
    {
        FatalErrorInFunction
            << "Field " << this->name()
            << " was not constructed with a persistent mean volField"
            << abort(FatalError);
    }

    updateMeanField(meanFieldPtr_());
}

template<class Type>
void dgField<Type>::updateMeanFieldCellIfPresent(const label cellI) const
{
    if (!meanFieldPtr_.valid())
    {
        return;
    }

    updateMeanFieldCell(meanFieldPtr_(), cellI);
}

template<class Type>
const GeometricField<Type, fvPatchField, volMesh>&
dgField<Type>::meanField() const
{
    updateMeanField();

    return meanFieldPtr_();
}

template<class Type>
void dgField<Type>::interpolateFromDof(const label cellI)
{
    if (!dofPtr_)
    {
        FatalErrorInFunction
            << "Attempt to interpolate field " << this->name()
            << " from non-existing DOF storage"
            << abort(FatalError);
    }

    if (hasGaussStorage(cellI))
    {
        gaussFields_[cellI].interpolateFromDof();
    }
    updateMeanFieldCellIfPresent(cellI);
}

template<class Type>
void dgField<Type>::updateCellDof(const label cellI)
{
    if (!dofPtr_)
    {
        FatalErrorInFunction
            << "Attempt to update DOF storage for field " << this->name()
            << " without DOF storage"
            << abort(FatalError);
    }

    dofPtr_->updateCellDof(cellI);
}

template<class Type>
void dgField<Type>::setGaussField
(
    const label cellI,
    const GaussField<Type>& field
)
{
    gaussFields_[cellI] = field;
    updateMeanFieldCellIfPresent(cellI);
}

template<class Type>
bool dgField<Type>::writeData(Ostream& os) const
{
    /*
    if (declareFVMField_)
    {
        updateFVMField();

        return FVMFieldPtr_().writeData(os);
    }
    */

    if (declareMeanField_)
    {
        updateMeanField();

        return meanFieldPtr_().writeData(os);
    }

    return cellAverageVolField().cref().writeData(os);
}

template<class Type>
bool dgField<Type>::writeObject
(
    IOstreamOption streamOpt,
    const bool writeOnProc
) const
{
    if (dofPtr_)
    {
        dofPtr_->write();
    }

    /*
    if (declareFVMField_)
    {
        updateFVMField();

        return FVMFieldPtr_().writeObject(streamOpt, writeOnProc);
    }
    */

    if (declareMeanField_)
    {
        updateMeanField();

        return meanFieldPtr_().writeObject(streamOpt, writeOnProc);
    }

    tmp<GeometricField<Type, fvPatchField, volMesh>> tAvgField =
        cellAverageVolField();

    return tAvgField.ref().writeObject(streamOpt, writeOnProc);
}

template<class Type>
dgField<Type>& dgField<Type>::operator=
(
    const Type& value
)
{
    const label nCells = mesh_.nCells();
    for (label cellI = 0; cellI < nCells; ++cellI)
    {
        gaussFields_[cellI] = value;
    }

    if (meanFieldPtr_.valid())
    {
        updateMeanField();
    }

    return *this;
}

} // End namespace Foam

#endif
// ************************************************************************* //
