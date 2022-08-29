

PtrList<scalarField> c0(zInterval.size());
forAll(c0, kk)
{
    c0.set
    (
        kk,
        new scalarField(z2Interval.size(), 0.0)
    );
}

PtrList<scalarField> cMax(zInterval.size());
forAll(cMax, kk)
{
    cMax.set
    (
        kk,
        new scalarField(z2Interval.size(), 0.0)
    );
}

PtrList<scalarField> cEnd(zInterval.size());
forAll(cEnd, kk)
{
    cEnd.set
    (
        kk,
        new scalarField(z2Interval.size(), 0.0)
    );
}
/*
forAll(cEnd, kk)
{
    cEnd.set
    (
        kk,
        new scalarField(z2Interval.size(), 0.0)
    );
}*/

/*

PtrList<PtrList<scalarField>> VirtualYEquilibrium(nVirtualSpecies);
forAll(VirtualYEquilibrium, nvi)
{
    VirtualYEquilibrium.set
    (
        nvi,
        new scalarField(zInterval.size(), 0)
    );
    forAll(VirtualYEquilibrium[nvi], kk)
    {
        VirtualYEquilibrium[nvi].set
        (
            kk,
            new scalarField(z2Interval.size(), 0.0)
        );
    }
}


PtrList<PtrList<scalarField>> OutputYEquilibrium(nOutputSpecies);
forAll(OutputYEquilibrium, nvi)
{
    OutputYEquilibrium.set
    (
        nvi,
        new scalarField(zInterval.size(), 0)
    );
    forAll(OutputYEquilibrium[nvi], kk)
    {
        OutputYEquilibrium[nvi].set
        (
            kk,
            new scalarField(z2Interval.size(), 0.0)
        );
    }
}
*/
