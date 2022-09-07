PtrList<volScalarField> RRi(Y.size());

forAll(RRi, ns)
{
    RRi.set
    (
        ns,
        new volScalarField
        (
            IOobject
            (
                "RRi" + Y[ns].name(),
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            mesh,
            dimensionedScalar("zero", dimDensity/dimTime, 0.0)
        )
    );
}

PtrList<volScalarField> RROi(Youtput.size());

forAll(RROi, ns)
{
    RROi.set
    (
        ns,
        new volScalarField
        (
            IOobject
            (
                "RROi" + Youtput[ns].name(),
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            mesh,
            dimensionedScalar("zero", dimDensity/dimTime, 0.0)
        )
    );
}

volScalarField pvS
(
    IOobject
    (
        "pvS",
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimDensity/dimTime, 0.0)
);


volScalarField tabSh
(
    IOobject
    (
        "tabSh",
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimEnergy/dimMass/dimTime, 0.0)
);

