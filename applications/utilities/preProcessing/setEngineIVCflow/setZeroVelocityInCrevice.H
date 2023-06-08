forAll(mesh.C(), celli)
{
    scalar curZ = mesh.C()[celli].z();
    scalar curR = ::sqrt
    (
        ::sqr(mesh.C()[celli].x())
        +
        ::sqr(mesh.C()[celli].y())
    );

    if
    (
        curZ <= creviceMaxZ
        &&
        curR > pistonRadius
    )
    {
        U[celli] = vector(0, 0, 0);
    }
}
