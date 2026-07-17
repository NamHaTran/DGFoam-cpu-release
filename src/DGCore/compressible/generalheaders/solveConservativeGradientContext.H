// Generic conservative-gradient projection.
//
// Core fields and additional fields are paired by their stable context index:
//     scalar conservative -> vector gradient
//     vector conservative -> tensor gradient
//
// Adding another conservative field therefore requires only adding its
// gradient at the same position in the gradient context.
massProjection.clearResiduals();

const dgAdditionalFieldRegistry& additionalConservative =
    stateFields.conservative.additionalFields();
const dgAdditionalFieldRegistry& additionalGradients =
    stateFields.conservativeGrad.additionalFields();

if (additionalConservative.size() != additionalGradients.size())
{
    FatalErrorInFunction
        << "Conservative and conservative-gradient contexts have different "
        << "numbers of additional fields: " << additionalConservative.size()
        << " and " << additionalGradients.size() << exit(FatalError);
}

forAll(mesh.cells(), cellI)
{
    const dgBasisField& basisField = dgMesh.basisField(cellI);

    auxEqnResidual<scalar> scalarResidual(basisField);
    const label rhoTermI = scalarResidual.addTerm
    (
        stateFields.conservative.rho().gaussFields()[cellI]
    );
    const label energyTermI = scalarResidual.addTerm
    (
        stateFields.conservative.E().gaussFields()[cellI]
    );

    auxEqnResidual<vector> vectorResidual(basisField);
    const label momentumTermI = vectorResidual.addTerm
    (
        stateFields.conservative.rhoU().gaussFields()[cellI]
    );

    List<label> additionalTermIds(additionalConservative.size(), -1);

    for (label fieldI = 0; fieldI < additionalConservative.size(); ++fieldI)
    {
        const dgFieldContextEntry& fieldEntry =
            additionalConservative[fieldI];
        const dgFieldContextEntry& gradientEntry =
            additionalGradients[fieldI];

        if (fieldEntry.isType<scalar>() && gradientEntry.isType<vector>())
        {
            additionalTermIds[fieldI] = scalarResidual.addTerm
            (
                fieldEntry.field<scalar>().gaussFields()[cellI]
            );
        }
        else if
        (
            fieldEntry.isType<vector>()
         && gradientEntry.isType<tensor>()
        )
        {
            additionalTermIds[fieldI] = vectorResidual.addTerm
            (
                fieldEntry.field<vector>().gaussFields()[cellI]
            );
        }
        else
        {
            FatalErrorInFunction
                << "Unsupported conservative/gradient context pair "
                << fieldEntry.name() << " (" << fieldEntry.valueType()
                << ") -> " << gradientEntry.name() << " ("
                << gradientEntry.valueType() << ')' << exit(FatalError);
        }
    }

    scalarResidual.calcResidual();
    vectorResidual.calcResidual();

    massProjection.addResidual
    (
        stateFields.conservativeGrad.rho().name(),
        cellI,
        scalarResidual.R(rhoTermI)
    );
    massProjection.addResidual
    (
        stateFields.conservativeGrad.rhoU().name(),
        cellI,
        vectorResidual.R(momentumTermI)
    );
    massProjection.addResidual
    (
        stateFields.conservativeGrad.E().name(),
        cellI,
        scalarResidual.R(energyTermI)
    );

    for (label fieldI = 0; fieldI < additionalConservative.size(); ++fieldI)
    {
        const dgFieldContextEntry& fieldEntry =
            additionalConservative[fieldI];
        const dgFieldContextEntry& gradientEntry =
            additionalGradients[fieldI];

        if (fieldEntry.isType<scalar>())
        {
            massProjection.addResidual
            (
                gradientEntry.name(),
                cellI,
                scalarResidual.R(additionalTermIds[fieldI])
            );
        }
        else
        {
            massProjection.addResidual
            (
                gradientEntry.name(),
                cellI,
                vectorResidual.R(additionalTermIds[fieldI])
            );
        }
    }
}

forAll(mesh.cells(), cellI)
{
    massProjection.solve(cellI);
}

// Re-interpolate all projected DoFs after every cell has been solved so that
// neighbour-side face values observe the final projected state.
forAll(mesh.cells(), cellI)
{
    stateFields.conservativeGrad.interpolateFromDof(cellI);
}

stateFields.conservativeGrad.synch();
