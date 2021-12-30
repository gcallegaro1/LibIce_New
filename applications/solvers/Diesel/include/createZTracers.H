PtrList<volScalarField> Ztracers(parcels.injectors().size()); 

forAll(Ztracers, i)
{
    Ztracers.set
    (
        i,
        new volScalarField
        (
            IOobject
            (
                "Ztracer"+Foam::name(i),
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            Z
        )
    );
}
