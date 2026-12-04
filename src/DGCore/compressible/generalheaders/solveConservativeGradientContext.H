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
    sRes.addTerm
    (
        stateFields.conservative.rho().gaussFields()[cellI],
        stateFields.conservativeGrad.rho().dof()[cellI].dof()
    );
    sRes.addTerm
    (
        stateFields.conservative.E().gaussFields()[cellI],
        stateFields.conservativeGrad.E().dof()[cellI].dof()
    );

    auxEqnResidual<vector> vectorRes(basisField);
    vectorRes.addTerm
    (
        stateFields.conservative.rhoU().gaussFields()[cellI],
        stateFields.conservativeGrad.rhoU().dof()[cellI].dof()
    );

    for (label fieldI = 0; fieldI < additionalCons.size(); ++fieldI)
    {
        const dgFieldContextEntry& fieldEntry =
            additionalCons[fieldI];
        const dgFieldContextEntry& gradientEntry =
            additionalGradients[fieldI];

        if (fieldEntry.isType<scalar>() && gradientEntry.isType<vector>())
        {
            sRes.addTerm
            (
                fieldEntry.field<scalar>().gaussFields()[cellI],
                gradientEntry.field<vector>().dof()[cellI].dof()
            );
        }
        else if
        (
            fieldEntry.isType<vector>()
         && gradientEntry.isType<tensor>()
        )
        {
            vectorRes.addTerm
            (
                fieldEntry.field<vector>().gaussFields()[cellI],
                gradientEntry.field<tensor>().dof()[cellI].dof()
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

limiterMgr.correctAux();

// Re-interpolate all projected DoFs after every cell has been solved so that
// neighbour-side face values observe the final projected state.
forAll(mesh.cells(), cellI)
{
    stateFields.conservativeGrad.interpolateFromDof(cellI);
}

stateFields.conservativeGrad.synch();
