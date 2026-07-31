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

Class
    Foam::dgFieldContextEntry

Description
    dgFieldContextEntry provides a type-erased, non-owning wrapper around one
    DG field for use by field context registries.

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgFieldContextEntry_H
#define Foam_dgFieldContextEntry_H

#include "dgField.H"
#include "pTraits.H"
#include "word.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class dgFieldContextEntry Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::dgFieldContextEntry
 * \brief Non-owning type-erased wrapper around one DG field
 *
 * \details
 * dgFieldContextEntry stores the name, runtime value type, component count,
 * and a raw pointer to one \c dgField object. Small function pointers recover
 * the typed operations needed by field registries without requiring a common
 * virtual base class.
 *
 * The wrapped field is referenced but not owned. It must remain alive for the
 * lifetime of the entry.
 */
class dgFieldContextEntry
{
private:

    /** Registered field name */
    word name_;

    /** Runtime value type name from \c pTraits<Type>::typeName */
    word valueType_;

    /** Number of components per field value */
    label nComponents_;

    /** Type-erased pointer to the wrapped field */
    void* field_;

    /** Type-erased synchronisation callback */
    void (*synchronise_)(void*);

    /** Type-erased cell interpolation callback */
    void (*interpolateCell_)(void*, label);

    /** Dispatch \c synch() to the concrete field type */
    template<class Type>
    static void synchroniseField(void* field)
    {
        static_cast<dgField<Type>*>(field)->synch();
    }

    /** Dispatch \c interpolateFromDof() to the concrete field type */
    template<class Type>
    static void interpolateFieldCell(void* field, const label cellI)
    {
        dgField<Type>& typedField = *static_cast<dgField<Type>*>(field);

        if (!typedField.hasDof())
        {
            FatalErrorInFunction
                << "Cannot interpolate field " << typedField.name()
                << " because it has no DoF storage" << exit(FatalError);
        }

        typedField.interpolateFromDof(cellI);
    }

public:

    /**
     * \brief Default-construct an empty placeholder entry
     *
     * Required by OpenFOAM \c List and \c DynamicList storage. Entries exposed
     * by a registry are populated before use.
     */
    dgFieldContextEntry()
    :
        name_(word::null),
        valueType_(word::null),
        nComponents_(0),
        field_(nullptr),
        synchronise_(nullptr),
        interpolateCell_(nullptr)
    {}

    /**
     * \brief Construct an entry for one typed DG field
     * \param field Source field to expose through the registry
     */
    template<class Type>
    explicit dgFieldContextEntry(dgField<Type>& field)
    :
        name_(field.name()),
        valueType_(pTraits<Type>::typeName),
        nComponents_(pTraits<Type>::nComponents),
        field_(&field),
        synchronise_(&synchroniseField<Type>),
        interpolateCell_(&interpolateFieldCell<Type>)
    {}

    /** Return the registered field name. */
    const word& name() const
    {
        return name_;
    }

    /** Return the runtime value type name. */
    const word& valueType() const
    {
        return valueType_;
    }

    /** Return the number of components stored by the field value type. */
    label nComponents() const
    {
        return nComponents_;
    }

    /** Return true when the wrapped field stores values of \c Type. */
    template<class Type>
    bool isType() const
    {
        return valueType_ == pTraits<Type>::typeName;
    }

    /**
     * \brief Return the wrapped field as a concrete \c dgField<Type>
     *
     * A fatal error is raised when \c Type does not match the registered
     * runtime value type.
     */
    template<class Type>
    dgField<Type>& field() const
    {
        if (!isType<Type>())
        {
            FatalErrorInFunction
                << "Field " << name_ << " stores values of type "
                << valueType_ << ", not " << pTraits<Type>::typeName
                << exit(FatalError);
        }

        return *static_cast<dgField<Type>*>(field_);
    }

    /** Synchronise the wrapped field. */
    void synch() const
    {
        synchronise_(field_);
    }

    /**
     * \brief Interpolate the wrapped field from DoF storage for one cell
     * \param cellI Cell index to rebuild
     */
    void interpolateFromDof(const label cellI) const
    {
        interpolateCell_(field_, cellI);
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
