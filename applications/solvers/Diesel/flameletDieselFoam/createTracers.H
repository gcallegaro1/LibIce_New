

PtrList<volScalarField> Ytracers(Y.size());

forAll(Ytracers, kk)
{

    IOobject Ytheader
    (
        //"Yt" + Y[kk].name(),
        Y[kk].name()+"unburnt",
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
                    Y[kk].name()+"unburnt",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh
            )
        );

        Info << "READ " << Y[kk].name() << "unburnt, max = " << max(Ytracers[kk]).value() << ", min = " << min(Ytracers[kk]).value() << endl;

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
                    Y[kk].name()+"unburnt",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                Y[kk]
            )
        );

        Info << "NO READ " << Y[kk].name() << "unburnt, max = " << max(Ytracers[kk]).value() << ", min = " << min(Ytracers[kk]).value() << endl;
        

    }

}
