
fvMesh meshPSR
(
    IOobject
    (
        fvMesh::defaultRegion,
        runTimePSR.timeName(),
        runTimePSR,
        IOobject::READ_IF_PRESENT
    ),
    xferMove<Field<vector> >(points),
    faces.xfer(),
    owner.xfer(),
    neighbour.xfer()
);

List<polyPatch*> patchesPSR(1);

patchesPSR[0] = new emptyPolyPatch
(
    "boundary",
    6,
    0,
    0,
    meshPSR.boundaryMesh(),
    emptyPolyPatch::typeName
);

meshPSR.addFvPatches(patchesPSR);
