volScalarField hInit0 = thermo.he();
PtrList<volScalarField> YInit0(Y.size());

forAll(YInit0, kk)
{
    YInit0.set
    (
        kk,
        new volScalarField("YInit"+Y[kk].name(), Y[kk])
    );
}
Info << "YInit0.size(): " << YInit0.size() << endl;
