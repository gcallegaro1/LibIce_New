forAll(meshForSwirl.C(), celli)
{
    scalar curZ = meshForSwirl.C()[celli].z();
    scalar curR = ::sqrt
    (
        ::sqr(meshForSwirl.C()[celli].x())
        +
        ::sqr(meshForSwirl.C()[celli].y())
    );

    if
    (
        curZ <= maxZPiston
        &&
        curR > pistonRadius
    )
    {
        U[celli] = vector(0, 0, 0);
    }
}
