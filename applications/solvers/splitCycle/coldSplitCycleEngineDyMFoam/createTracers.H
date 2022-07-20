PtrList<volScalarField> Ytracers(Y.size());

forAll(Ytracers, kk)
{

    IOobject Ytheader
    (
        //"Yt" + Y[kk].name(),
        "Yt"+Y[kk].name(),
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ
    );

    // check if field exists and can be read
    if (Ytheader.typeHeaderOk<volScalarField>(true))
    {
        Ytracers.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "Yt"+Y[kk].name(),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh
            )
        );
    }
    else
    {

        Ytracers.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "Yt"+Y[kk].name(),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                Y[kk]
            )
        );

    }

}
