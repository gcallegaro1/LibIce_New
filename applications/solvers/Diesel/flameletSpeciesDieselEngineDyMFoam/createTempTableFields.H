

PtrList<volScalarField> YtmpTab(Y.size());

forAll(YtmpTab, kk)
{

    IOobject Ytheader
    (
        //"Yt" + Y[kk].name(),
        Y[kk].name()+"tmpTab",
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ
    );

    // check if field exists and can be read
    if (Ytheader.typeHeaderOk<volScalarField>(true))
    {

        YtmpTab.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    Y[kk].name()+"TmpTab",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                ),
                mesh
            )
        );

        Info << "READ " << YtmpTab[kk].name() << "unburnt, max = " << max(YtmpTab[kk]).value() << ", min = " << min(YtmpTab[kk]).value() << endl;

    }
    else
    {

        YtmpTab.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    Y[kk].name()+"TmpTab",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                Y[kk]
            )
        );

        Info << "NO READ " << YtmpTab[kk].name() << "unburnt, max = " << max(YtmpTab[kk]).value() << ", min = " << min(YtmpTab[kk]).value() << endl;


    }

}
