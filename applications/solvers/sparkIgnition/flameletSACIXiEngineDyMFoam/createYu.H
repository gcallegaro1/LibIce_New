
PtrList<volScalarField> Yunburned(Y.size());

forAll(Yunburned, kk)
{

    IOobject Ytheader
    (
        "Yunb" + Y[kk].name(),
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ
    );

    // check if field exists and can be read
    if (Ytheader.typeHeaderOk<volScalarField>(true))
    {

        Yunburned.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "Yunb" + Y[kk].name(),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh
            )
        );

        Info << "READ Yunb " << Y[kk].name() << ", max = " << max(Yunburned[kk]).value() << ", min = " << min(Yunburned[kk]).value() << endl;

    }
    else
    {

        Yunburned.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "Yunb" + Y[kk].name(),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                Y[kk]
            )
        );

        Info << "NO READ Yt " << Y[kk].name() << ", max = " << max(Yunburned[kk]).value() << ", min = " << min(Yunburned[kk]).value() << endl;
        

    }

}



PtrList<volScalarField> YOutputUnb(Youtput.size());

forAll(YOutputUnb, kk)
{

    IOobject Ytheader
    (
        "YOutputUnb" + Youtput[kk].name(),
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ
    );

    // check if field exists and can be read
    if (Ytheader.typeHeaderOk<volScalarField>(true))
    {

        YOutputUnb.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "YOutputUnb" + Youtput[kk].name(),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh
            )
        );

        Info << "READ Yt " << Youtput[kk].name() << ", max = " << max(YOutputUnb[kk]).value() << ", min = " << min(YOutputUnb[kk]).value() << endl;

    }
    else
    {

        YOutputUnb.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "YOutputUnb" + Youtput[kk].name(),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                Youtput[kk]
            )
        );

        Info << "NO READ Yt " << Youtput[kk].name() << ", max = " << max(YOutputUnb[kk]).value() << ", min = " << min(YOutputUnb[kk]).value() << endl;


    }

}
