/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | DGFoam
   \\    /   O peration     |
    \\  /    A nd           | CPU DG field contexts
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of DGFoam and is distributed under the GNU GPL v3.

Class
    Foam::dgConservativeFieldContext
    Foam::dgConservativeGradientFieldContext
    Foam::dgPrimitiveFieldContext
    Foam::dgPrimitiveGradientFieldContext
    Foam::dgThermophysicalFieldContext

Description
    Non-owning CPU-side groupings of the fields that form a compressible DG
    state. Core fields retain named, strongly typed accessors. Additional
    fields are registered in a stable order and receive a context-local ID.

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgFieldContext_H
#define Foam_dgFieldContext_H

#include "dgField.H"
#include "DynamicList.H"
#include "word.H"
#include "pTraits.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class dgFieldContextEntry Declaration
\*---------------------------------------------------------------------------*/

class dgFieldContextEntry
{
    word name_;
    word valueType_;
    label nComponents_;
    void* field_;
    void (*synchronise_)(void*);
    void (*interpolateCell_)(void*, label);

    template<class Type>
    static void synchroniseField(void* field)
    {
        static_cast<dgField<Type>*>(field)->synch();
    }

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

    // Required by OpenFOAM List/DynamicList storage. Entries exposed by a
    // registry are always populated before use.
    dgFieldContextEntry()
    :
        name_(word::null),
        valueType_(word::null),
        nComponents_(0),
        field_(nullptr),
        synchronise_(nullptr),
        interpolateCell_(nullptr)
    {}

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

    const word& name() const
    {
        return name_;
    }

    const word& valueType() const
    {
        return valueType_;
    }

    label nComponents() const
    {
        return nComponents_;
    }

    template<class Type>
    bool isType() const
    {
        return valueType_ == pTraits<Type>::typeName;
    }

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

    void synch() const
    {
        synchronise_(field_);
    }

    void interpolateFromDof(const label cellI) const
    {
        interpolateCell_(field_, cellI);
    }
};


/*---------------------------------------------------------------------------*\
                 Class dgAdditionalFieldRegistry Declaration
\*---------------------------------------------------------------------------*/

class dgAdditionalFieldRegistry
{
    DynamicList<dgFieldContextEntry> fields_;

public:

    dgAdditionalFieldRegistry() = default;
    dgAdditionalFieldRegistry(const dgAdditionalFieldRegistry&) = delete;
    void operator=(const dgAdditionalFieldRegistry&) = delete;

    label size() const
    {
        return fields_.size();
    }

    bool empty() const
    {
        return fields_.empty();
    }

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

    bool found(const word& name) const
    {
        return find(name) >= 0;
    }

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

    const dgFieldContextEntry& operator[](const label fieldI) const
    {
        return fields_[fieldI];
    }

    dgFieldContextEntry& operator[](const label fieldI)
    {
        return fields_[fieldI];
    }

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

    void synch() const
    {
        forAll(fields_, fieldI)
        {
            fields_[fieldI].synch();
        }
    }

    void interpolateFromDof(const label cellI) const
    {
        forAll(fields_, fieldI)
        {
            fields_[fieldI].interpolateFromDof(cellI);
        }
    }
};


/*---------------------------------------------------------------------------*\
               Class dgConservativeFieldContext Declaration
\*---------------------------------------------------------------------------*/

class dgConservativeFieldContext
{
    dgField<scalar>& rho_;
    dgField<vector>& rhoU_;
    dgField<scalar>& E_;
    dgAdditionalFieldRegistry additional_;

public:

    dgConservativeFieldContext
    (
        dgField<scalar>& rho,
        dgField<vector>& rhoU,
        dgField<scalar>& E
    )
    :
        rho_(rho),
        rhoU_(rhoU),
        E_(E),
        additional_()
    {}

    dgConservativeFieldContext
    (
        dgField<scalar>& rho,
        dgField<vector>& rhoU,
        dgField<scalar>& E,
        dgField<scalar>& scalarField
    )
    :
        dgConservativeFieldContext(rho, rhoU, E)
    {
        registerField(scalarField);
    }

    dgField<scalar>& rho() const { return rho_; }
    dgField<vector>& rhoU() const { return rhoU_; }
    dgField<scalar>& E() const { return E_; }

    template<class Type>
    label registerField(dgField<Type>& field)
    {
        if
        (
            field.name() == rho_.name()
         || field.name() == rhoU_.name()
         || field.name() == E_.name()
        )
        {
            FatalErrorInFunction
                << "Core conservative field " << field.name()
                << " cannot also be registered as an additional field"
                << exit(FatalError);
        }

        return additional_.registerField(field);
    }

    const dgAdditionalFieldRegistry& additionalFields() const
    {
        return additional_;
    }

    dgAdditionalFieldRegistry& additionalFieldsRef()
    {
        return additional_;
    }

    void synch() const
    {
        rho_.synch();
        rhoU_.synch();
        E_.synch();
        additional_.synch();
    }

    void interpolateFromDof(const label cellI) const
    {
        rho_.interpolateFromDof(cellI);
        rhoU_.interpolateFromDof(cellI);
        E_.interpolateFromDof(cellI);
        additional_.interpolateFromDof(cellI);
    }
};


/*---------------------------------------------------------------------------*\
           Class dgConservativeGradientFieldContext Declaration
\*---------------------------------------------------------------------------*/

class dgConservativeGradientFieldContext
{
    dgField<vector>& rho_;
    dgField<tensor>& rhoU_;
    dgField<vector>& E_;
    dgAdditionalFieldRegistry additional_;

public:

    dgConservativeGradientFieldContext
    (
        dgField<vector>& rho,
        dgField<tensor>& rhoU,
        dgField<vector>& E
    )
    :
        rho_(rho),
        rhoU_(rhoU),
        E_(E),
        additional_()
    {}

    dgConservativeGradientFieldContext
    (
        dgField<vector>& rho,
        dgField<tensor>& rhoU,
        dgField<vector>& E,
        dgField<vector>& scalarGradient
    )
    :
        dgConservativeGradientFieldContext(rho, rhoU, E)
    {
        registerField(scalarGradient);
    }

    dgField<vector>& rho() const { return rho_; }
    dgField<tensor>& rhoU() const { return rhoU_; }
    dgField<vector>& E() const { return E_; }

    template<class Type>
    label registerField(dgField<Type>& field)
    {
        return additional_.registerField(field);
    }

    template<class Type>
    label registerField(const label conservativeFieldId, dgField<Type>& field)
    {
        const label gradientFieldId = additional_.registerField(field);

        if (gradientFieldId != conservativeFieldId)
        {
            FatalErrorInFunction
                << "Gradient field " << field.name() << " received ID "
                << gradientFieldId << " but its conservative field has ID "
                << conservativeFieldId << exit(FatalError);
        }

        return gradientFieldId;
    }

    const dgAdditionalFieldRegistry& additionalFields() const
    {
        return additional_;
    }

    dgAdditionalFieldRegistry& additionalFieldsRef()
    {
        return additional_;
    }

    void synch() const
    {
        rho_.synch();
        rhoU_.synch();
        E_.synch();
        additional_.synch();
    }

    void interpolateFromDof(const label cellI) const
    {
        rho_.interpolateFromDof(cellI);
        rhoU_.interpolateFromDof(cellI);
        E_.interpolateFromDof(cellI);
        additional_.interpolateFromDof(cellI);
    }
};


/*---------------------------------------------------------------------------*\
                 Class dgPrimitiveFieldContext Declaration
\*---------------------------------------------------------------------------*/

class dgPrimitiveFieldContext
{
    dgField<scalar>& rho_;
    dgField<vector>& U_;
    dgField<scalar>& T_;
    dgField<scalar>& p_;
    dgAdditionalFieldRegistry additional_;

public:

    dgPrimitiveFieldContext
    (
        dgField<scalar>& rho,
        dgField<vector>& U,
        dgField<scalar>& T,
        dgField<scalar>& p
    )
    :
        rho_(rho),
        U_(U),
        T_(T),
        p_(p),
        additional_()
    {}

    dgPrimitiveFieldContext
    (
        dgField<scalar>& rho,
        dgField<vector>& U,
        dgField<scalar>& T,
        dgField<scalar>& p,
        dgField<scalar>& scalarField
    )
    :
        dgPrimitiveFieldContext(rho, U, T, p)
    {
        registerField(scalarField);
    }

    dgField<scalar>& rho() const { return rho_; }
    dgField<vector>& U() const { return U_; }
    dgField<scalar>& T() const { return T_; }
    dgField<scalar>& p() const { return p_; }

    template<class Type>
    label registerField(dgField<Type>& field)
    {
        return additional_.registerField(field);
    }

    const dgAdditionalFieldRegistry& additionalFields() const
    {
        return additional_;
    }

    dgAdditionalFieldRegistry& additionalFieldsRef()
    {
        return additional_;
    }

    void synch() const
    {
        rho_.synch();
        U_.synch();
        T_.synch();
        p_.synch();
        additional_.synch();
    }
};


/*---------------------------------------------------------------------------*\
             Class dgPrimitiveGradientFieldContext Declaration
\*---------------------------------------------------------------------------*/

class dgPrimitiveGradientFieldContext
{
    dgField<tensor>& U_;
    dgField<vector>& T_;
    dgField<vector>& p_;
    dgAdditionalFieldRegistry additional_;

public:

    dgPrimitiveGradientFieldContext
    (
        dgField<tensor>& U,
        dgField<vector>& T,
        dgField<vector>& p
    )
    :
        U_(U),
        T_(T),
        p_(p),
        additional_()
    {}

    dgPrimitiveGradientFieldContext
    (
        dgField<tensor>& U,
        dgField<vector>& T,
        dgField<vector>& p,
        dgField<vector>& scalarGradient
    )
    :
        dgPrimitiveGradientFieldContext(U, T, p)
    {
        registerField(scalarGradient);
    }

    dgField<tensor>& U() const { return U_; }
    dgField<vector>& T() const { return T_; }
    dgField<vector>& p() const { return p_; }

    template<class Type>
    label registerField(dgField<Type>& field)
    {
        return additional_.registerField(field);
    }

    template<class Type>
    label registerField(const label primitiveFieldId, dgField<Type>& field)
    {
        const label gradientFieldId = additional_.registerField(field);

        if (gradientFieldId != primitiveFieldId)
        {
            FatalErrorInFunction
                << "Primitive-gradient field " << field.name()
                << " received ID " << gradientFieldId
                << " but its primitive field has ID " << primitiveFieldId
                << exit(FatalError);
        }

        return gradientFieldId;
    }

    const dgAdditionalFieldRegistry& additionalFields() const
    {
        return additional_;
    }

    dgAdditionalFieldRegistry& additionalFieldsRef()
    {
        return additional_;
    }

    void synch() const
    {
        U_.synch();
        T_.synch();
        p_.synch();
        additional_.synch();
    }
};


/*---------------------------------------------------------------------------*\
             Class dgThermophysicalFieldContext Declaration
\*---------------------------------------------------------------------------*/

class dgThermophysicalFieldContext
{
    dgField<scalar>& he_;
    dgField<scalar>& a_;
    dgField<scalar>& mu_;
    dgField<scalar>& kappa_;
    dgAdditionalFieldRegistry additional_;

public:

    dgThermophysicalFieldContext
    (
        dgField<scalar>& he,
        dgField<scalar>& a,
        dgField<scalar>& mu,
        dgField<scalar>& kappa
    )
    :
        he_(he),
        a_(a),
        mu_(mu),
        kappa_(kappa),
        additional_()
    {}

    dgField<scalar>& he() const { return he_; }
    dgField<scalar>& a() const { return a_; }
    dgField<scalar>& mu() const { return mu_; }
    dgField<scalar>& kappa() const { return kappa_; }

    template<class Type>
    label registerField(dgField<Type>& field)
    {
        return additional_.registerField(field);
    }

    const dgAdditionalFieldRegistry& additionalFields() const
    {
        return additional_;
    }

    dgAdditionalFieldRegistry& additionalFieldsRef()
    {
        return additional_;
    }
};


/*---------------------------------------------------------------------------*\
             Struct dgCompressibleStateContext Declaration
\*---------------------------------------------------------------------------*/

struct dgCompressibleStateContext
{
    dgConservativeFieldContext& conservative;
    dgConservativeGradientFieldContext& conservativeGrad;
    dgPrimitiveFieldContext& primitive;
    dgPrimitiveGradientFieldContext& primitiveGrad;
    const dgThermophysicalFieldContext& thermophysical;

    dgConservativeFieldContext& accessHostConservativeFields()
    {
        return conservative;
    }

    dgConservativeGradientFieldContext& accessHostConservativeGradFields()
    {
        return conservativeGrad;
    }

    dgPrimitiveFieldContext& accessHostPrimitiveFields()
    {
        return primitive;
    }

    dgPrimitiveGradientFieldContext& accessHostPrimitiveGradFields()
    {
        return primitiveGrad;
    }

    const dgThermophysicalFieldContext& accessHostThermophysicalFields() const
    {
        return thermophysical;
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
