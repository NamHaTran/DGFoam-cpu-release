/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\/     A nd           | www.openfoam.com
     \/                   |
-------------------------------------------------------------------------------
    Copyright (C) 2024-2026 Ha Nam Tran
-------------------------------------------------------------------------------
License
    This file is part of DGFoam.
\*---------------------------------------------------------------------------*/

#ifndef Foam_gpuDgCompressibleFixedValueBoundaryFieldContext_H
#define Foam_gpuDgCompressibleFixedValueBoundaryFieldContext_H

#include "dictionary.H"
#include "dgCompressibleBoundaryField.H"
#include "gpuDgCompressibleBoundaryFieldConfig.H"
#include "gpuBoundaryConfigWriteContext.H"
#include "tensor.H"
#include "vector.H"
#include "gpuDgCompressibleFixedValueBoundaryFieldConfig.H"

namespace Foam
{

namespace detail
{

inline void setGpuFixedValueVector
(
    scalar (&target)[3],
    const vector& value
)
{
    target[0] = value.x();
    target[1] = value.y();
    target[2] = value.z();
}

} // End namespace detail


inline void writeGpuDgCompressibleFixedValueBoundaryFieldContext
(
    const dictionary& dict,
    dgDeviceCompressibleFixedValueBoundaryFieldParams& params
)
{
    params.pValue = dict.get<scalar>("pValue");
    params.TValue = dict.get<scalar>("TValue");
    detail::setGpuFixedValueVector(params.UValue, dict.get<vector>("UValue"));
}

/** Serialize fixed-value parameters and additional-field values. */
inline void writeGpuBoundaryConfig
(
    idRegistry::modelTag
    <
        gpuBoundary::gpuDgCompressibleFixedValueBoundaryField
    >,
    const dgCompressibleBoundaryField& condition,
    const gpuBoundaryConfigWriteContext& context,
    dgDeviceCompressibleFixedValueBoundaryFieldParams& params
)
{
    const dictionary& dict = condition.configDictionary();
    writeGpuDgCompressibleFixedValueBoundaryFieldContext(dict, params);

    if
    (
        context.additionalFieldNames.size()
     != context.additionalFieldComponents.size()
    )
    {
        FatalErrorInFunction
            << "Additional field names/components size mismatch"
            << exit(FatalError);
    }

    forAll(context.additionalFieldNames, fieldI)
    {
        const word valueEntry(context.additionalFieldNames[fieldI] + "Value");
        const label nComponents = context.additionalFieldComponents[fieldI];

        if (!dict.found(valueEntry))
        {
            FatalIOErrorInFunction(dict)
                << "Boundary condition " << condition.type()
                << " requires entry '" << valueEntry
                << "' for additional field '"
                << context.additionalFieldNames[fieldI] << "'"
                << exit(FatalIOError);
        }

        dgDeviceAdditionalFixedValueEntry entry{};
        entry.fieldId = fieldI;
        entry.nComponents = nComponents;

        if (nComponents == 1)
        {
            entry.values[0] = dict.get<scalar>(valueEntry);
        }
        else if (nComponents == 3)
        {
            const vector value = dict.get<vector>(valueEntry);
            entry.values[0] = value.x();
            entry.values[1] = value.y();
            entry.values[2] = value.z();
        }
        else if (nComponents == 9)
        {
            const tensor value = dict.get<tensor>(valueEntry);
            for (label component = 0; component < 9; ++component)
            {
                entry.values[component] = value.component(component);
            }
        }
        else
        {
            FatalIOErrorInFunction(dict)
                << "Unsupported additional fixed-value field '"
                << context.additionalFieldNames[fieldI] << "' with "
                << nComponents << " components" << exit(FatalIOError);
        }

        context.additionalFixedValues.append(entry);
        ++context.config.nAdditionalFixedValues;
    }
}

} // End namespace Foam

#endif

// ************************************************************************* //
