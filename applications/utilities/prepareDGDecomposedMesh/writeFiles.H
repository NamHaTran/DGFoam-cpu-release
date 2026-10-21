
IOobject dgCellVertexLabelsIO
(
    "dgCellVertexLabels",
    polyMeshDir,
    runTime,
    IOobject::NO_READ,
    IOobject::NO_WRITE
);

OFstream vertexStream(dgCellVertexLabelsIO.objectPath());
dgCellVertexLabelsIO.writeHeader(vertexStream, "labelListList");
vertexStream << dgCellVertexLabels << nl;
vertexStream.check("writing dgCellVertexLabels");

IOobject dgFacePhysicGaussIO
(
    "dgFacePhysicGauss",
    polyMeshDir,
    runTime,
    IOobject::NO_READ,
    IOobject::NO_WRITE
);

OFstream os1(dgFacePhysicGaussIO.objectPath());
// Geometry must round-trip independently of the solution writePrecision.
os1.precision(std::numeric_limits<scalar>::max_digits10);
dgFacePhysicGaussIO.writeHeader(os1, "vectorListList");
os1 << dgFacePhysicGauss << nl;
os1.check("writing dgFacePhysicGauss");

IOobject dgFaceJacobianIO
(
    "dgFaceJacobian",
    polyMeshDir,
    runTime,
    IOobject::NO_READ,
    IOobject::NO_WRITE
);

OFstream os2(dgFaceJacobianIO.objectPath());
os2.precision(std::numeric_limits<scalar>::max_digits10);
dgFaceJacobianIO.writeHeader(os2, "scalarListList");
os2 << dgFaceJ2D << nl;
os2.check("writing dgFaceJacobian");
