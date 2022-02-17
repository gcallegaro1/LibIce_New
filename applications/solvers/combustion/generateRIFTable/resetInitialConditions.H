thermo.he() = hInit0;

forAll(Y, kk)
{
    Y[kk] = YInit0[kk];
    Y[kk].correctBoundaryConditions();
}

thermo.correct();
