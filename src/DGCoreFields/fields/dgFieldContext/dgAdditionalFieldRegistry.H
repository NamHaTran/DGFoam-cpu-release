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
    Foam::dgAdditionalFieldRegistry

Description
    dgAdditionalFieldRegistry stores additional DG fields in a stable
    registration order for CPU and GPU field contexts.

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgAdditionalFieldRegistry_H
#define Foam_dgAdditionalFieldRegistry_H

#include "DynamicList.H"
#include "dgFieldContextEntry.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
                 Class dgAdditionalFieldRegistry Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::dgAdditionalFieldRegistry
 * \brief Stable-order registry of additional DG fields
 *
 * \details
 * dgAdditionalFieldRegistry stores non-owning \c dgFieldContextEntry objects
 * for fields that are not part of a context's core state. Registration order
 * is preserved and serves as the context-local field ID shared by CPU and GPU
 * adapters.
 *
 * Re-registering the same field object returns its existing ID. Registering a
 * different field object with an existing name, or reusing a name with a
 * different value type, triggers a fatal error.
 */
class dgAdditionalFieldRegistry
{
private:

    /** Additional fields in stable registration order */
    DynamicList<dgFieldContextEntry> fields_;

public:

    /** Construct an empty registry. */
    dgAdditionalFieldRegistry() = default;

    /** Disallow copy construction. */
    dgAdditionalFieldRegistry(const dgAdditionalFieldRegistry&) = delete;

    /** Disallow copy assignment. */
    void operator=(const dgAdditionalFieldRegistry&) = delete;

    /** Return the number of registered additional fields. */
    label size() const
    {
        return fields_.size();
    }

    /** Return true when no additional fields are registered. */
    bool empty() const
    {
        return fields_.empty();
    }

    /**
     * \brief Return the registry-order ID for a named field
     * \return Field ID, or \c -1 when the name is absent
     */
    label find(const word& name) const
    {
        forAll(fields_, fieldI)
        {
            if (fields_[fieldI].name() == name)
            {
                return fieldI;
            }
        }

        return -1;
    }

    /** Return true when a field with the given name is registered. */
    bool found(const word& name) const
    {
        return find(name) >= 0;
    }

    /**
     * \brief Register one additional field and return its stable ID
     * \param field Additional field to expose through the registry
     * \return Registry-order field ID
     */
    template<class Type>
    label registerField(dgField<Type>& field)
    {
        const label existing = find(field.name());

        if (existing >= 0)
        {
            if (!fields_[existing].template isType<Type>())
            {
                FatalErrorInFunction
                    << "Field " << field.name()
                    << " is already registered with value type "
                    << fields_[existing].valueType() << exit(FatalError);
            }

            if (&fields_[existing].template field<Type>() != &field)
            {
                FatalErrorInFunction
                    << "A different field object named " << field.name()
                    << " is already registered" << exit(FatalError);
            }

            return existing;
        }

        const label fieldI = fields_.size();
        fields_.append(dgFieldContextEntry(field));
        return fieldI;
    }

    /** Return the entry at the given registry-order field ID. */
    const dgFieldContextEntry& operator[](const label fieldI) const
    {
        return fields_[fieldI];
    }

    /** Return a mutable entry at the given registry-order field ID. */
    dgFieldContextEntry& operator[](const label fieldI)
    {
        return fields_[fieldI];
    }

    /**
     * \brief Look up a named additional field with a concrete value type
     * \param name Registered field name
     * \return The typed DG field reference
     */
    template<class Type>
    dgField<Type>& lookup(const word& name) const
    {
        const label fieldI = find(name);

        if (fieldI < 0)
        {
            FatalErrorInFunction
                << "Additional DG field " << name << " is not registered"
                << exit(FatalError);
        }

        return fields_[fieldI].template field<Type>();
    }

    /** Synchronise every registered additional field. */
    void synch() const
    {
        forAll(fields_, fieldI)
        {
            fields_[fieldI].synch();
        }
    }

    /**
     * \brief Interpolate every registered additional field for one cell
     * \param cellI Cell index to rebuild
     */
    void interpolateFromDof(const label cellI) const
    {
        forAll(fields_, fieldI)
        {
            fields_[fieldI].interpolateFromDof(cellI);
        }
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
