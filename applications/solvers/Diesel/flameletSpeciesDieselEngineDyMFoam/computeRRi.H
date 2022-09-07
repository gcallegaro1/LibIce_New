Pout << "pre RRi" << endl;

flamelets->RRi
(
    runTime.deltaTValue(),
    pvS,
    RRi,
    RROi,
    Z,
    segZ2,
    pvForPVS,
    segC2,
    ChiSt,
    Tu,
    p,
    rho
);

Pout << "post RRi" << endl;

forAll(tabSh, celli)
{
    forAll(RRi, ns)
    {
        tabSh[celli] -= RRi[ns][celli]*gasProperties[ns].Hf();
    }
}

Pout << "post tabSh" << endl;

