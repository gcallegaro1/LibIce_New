

PtrList<scalarField> equilibriumC(zInterval.size());
forAll(equilibriumC, kk)
{
    equilibriumC.set
    (
        kk,
        new scalarField(z2Interval.size(), 0.0)
    );
}

PtrList<PtrList<scalarField> > virtualYAtEquilibrium(nVirtualSpecies);

forAll(virtualYAtEquilibrium, kk)
{
    virtualYAtEquilibrium.set
    (
        kk,
        new PtrList<scalarField>(zInterval.size())
    );

    forAll(virtualYAtEquilibrium[kk], jj)
    {
        virtualYAtEquilibrium[kk].set
        (
            jj,
            new scalarField(z2Interval.size(), 0)
        );
    }
}



PtrList<PtrList<scalarField> > YOutputAtEquilibrium(Youtput.size());

forAll(YOutputAtEquilibrium, kk)
{
    YOutputAtEquilibrium.set
    (
        kk,
        new PtrList<scalarField>(zInterval.size())
    );

    forAll(YOutputAtEquilibrium[kk], jj)
    {
        YOutputAtEquilibrium[kk].set
        (
            jj,
            new scalarField(z2Interval.size(), 0)
        );
    }
}


PtrList<scalarField> c0(zInterval.size());
forAll(c0, kk)
{
    c0.set
    (
        kk,
        new scalarField(z2Interval.size(), 0.0)
    );
}
