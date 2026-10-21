// Generic conservative-gradient projection.
//
// Core fields and additional fields are paired by their stable context index:
//     scalar conservative -> vector gradient
//     vector conservative -> tensor gradient
//
// Adding another conservative field therefore requires only adding its
// gradient at the same position in the gradient context.
massProjection.clearResiduals();

const dgAdditionalFieldRegistry& additionalCons =
    stateFields.conservative.additionalFields();
const dgAdditionalFieldRegistry& additionalGradients =
    stateFields.conservativeGrad.additionalFields();

forAll(mesh.cells(), cellI)
{
    const dgBasisField& basisField = dgMesh.basisField(cellI);

    auxEqnResidual<scalar> sRes(basisField);
    const label rhoTermI = sRes.addTerm
    (
        stateFields.conservative.rho().gaussFields()[cellI]
    );
    const label ETermI = sRes.addTerm
    (
        stateFields.conservative.E().gaussFields()[cellI]
    );

    auxEqnResidual<vector> vectorRes(basisField);
    const label MTermI = vectorRes.addTerm
    (
        stateFields.conservative.rhoU().gaussFields()[cellI]
    );

    List<label> additionalTermIds(additionalCons.size(), -1);

    for (label fieldI = 0; fieldI < additionalCons.size(); ++fieldI)
    {
        const dgFieldContextEntry& fieldEntry =
            additionalCons[fieldI];
        const dgFieldContextEntry& gradientEntry =
            additionalGradients[fieldI];

        if (fieldEntry.isType<scalar>() && gradientEntry.isType<vector>())
        {
            additionalTermIds[fieldI] = sRes.addTerm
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
            additionalTermIds[fieldI] = vectorRes.addTerm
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

    sRes.calcResidual();
    vectorRes.calcResidual();

    massProjection.addResidual
    (
        stateFields.conservativeGrad.rho().name(),
        cellI,
        sRes.R(rhoTermI)
    );
    massProjection.addResidual
    (
        stateFields.conservativeGrad.rhoU().name(),
        cellI,
        vectorRes.R(MTermI)
    );
    massProjection.addResidual
    (
        stateFields.conservativeGrad.E().name(),
        cellI,
        sRes.R(ETermI)
    );

    for (label fieldI = 0; fieldI < additionalCons.size(); ++fieldI)
    {
        const dgFieldContextEntry& fieldEntry =
            additionalCons[fieldI];
        const dgFieldContextEntry& gradientEntry =
            additionalGradients[fieldI];

        if (fieldEntry.isType<scalar>())
        {
            massProjection.addResidual
            (
                gradientEntry.name(),
                cellI,
                sRes.R(additionalTermIds[fieldI])
            );
        }
        else
        {
            massProjection.addResidual
            (
                gradientEntry.name(),
                cellI,
                vectorRes.R(additionalTermIds[fieldI])
            );
        }
    }
}

forAll(mesh.cells(), cellI)
{
    // Defer interpolation until every neighbour has its projected DoFs.
    massProjection.solve(cellI, false);
}

/*
Foam::debugTools::writeAuxiliaryResiduals
(
    timeDisc.stage(),
    dgMesh,
    massProjection,
    stateFields.conservativeGrad
);
*/

// Re-interpolate all projected DoFs after every cell has been solved so that
// neighbour-side face values observe the final projected state.
forAll(mesh.cells(), cellI)
{
    stateFields.conservativeGrad.interpolateFromDof(cellI);
}

stateFields.conservativeGrad.synch();
