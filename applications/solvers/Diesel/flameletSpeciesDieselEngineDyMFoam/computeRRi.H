const volScalarField& pvForPVS = const_cast<volScalarField&>
(mesh.lookupObject<volScalarField>(fieldNameForPvSource));

const volScalarField& TuForPVS = const_cast<volScalarField&>
(mesh.lookupObject<volScalarField>(TempNameForPvSource));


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


forAll(tabSh, celli)
{
    forAll(RRi, ns)
    {
        tabSh[celli] -= RRi[ns][celli]*gasProperties[ns].Hf();
    }
}


