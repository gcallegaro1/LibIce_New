


    Info << "Y = " << Y[0].size() << ", Youtput = " << Youtput[0].size()
            << ", Z = " << Z.size() << ", segZ2 = " << segZ2.size()
            << ", c = " << c.size() << ", segC2 = " << segC2.size()
            << ", Chi = " << Chi.size() << ", Tu = " << Tu.size()
            << ", p = " << p.size() << endl;


    volScalarField cCut = c;

    forAll(tuCut, celli)
    {
        tuCut[celli] = max(Tu[celli], flamelets->tMinForLibrary());
    }

    volScalarField TuMax("TuMax", Tu);
    volScalarField pCut("pCut", p);

    cMax = flamelets->cMax
    (
        runTime.deltaTValue(),
        Z,
        segZ2,
        normalizedC,
        segC2,
        Chi,
        tuCut,
        pCut,
        ShSource
    );


    normalizedC = c;
    normalizedC.correctBoundaryConditions();

    flamelets->updateComposition
    (
        Y,
        Youtput,
        Z,
        segZ2,
        normalizedC,
        segC2,
        Chi,
        tuCut,
        p
    );

    {

        label inertIndex = -1;
        volScalarField Yt("Yt", 0.0*Y[0]);

        for (label i = 0; i < Y.size(); i++)
        {
            volScalarField& Yi = Y[i];
            Yi.correctBoundaryConditions();
            if (Y[i].name() != inertSpecie)
            {
                Yi.max(0.0);
                Yt += Yi;
            }
            else
            {
                inertIndex = i;
            }
        }

        Y[inertIndex] = scalar(1) - Yt;
        Y[inertIndex].max(0.0);
    }

    forAll(Y, i)
    {
        Info << Y[i].name() << ", max = " << max(Y[i]).value() << ", min = " << min(Y[i]).value() << endl;
    }

    volScalarField noC =
    (
        IOobject
        (
            "zeroPv",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        0.0 * c
    );


    PtrList<volScalarField> Yout(0);

    if(!flamelets->assumeMixingLine())
    {
        flamelets->updateComposition
        (
            Ytracers,
            Yout,
            Z,
            segZ2,
            noC,
            segC2,
            Chi,
            tuCut,
            p
        );
    }
    else
    {
        flamelets->updateComposition
        (
            Ytracers,
            Yout,
            0.0*Z,
            0.0*segZ2,
            noC,
            0.0*segC2,
            Chi,
            tuCut,
            p
        );
    }

    {

        label inertIndex = -1;
        volScalarField Yt("Yt", 0.0*Y[0]);

        for (label i = 0; i < Y.size(); i++)
        {
            volScalarField& Yi = Ytracers[i];
            Yi.correctBoundaryConditions();
            if (Y[i].name() != inertSpecie)
            {
                Yi.max(0.0);
                Yt += Yi;
            }
            else
            {
                inertIndex = i;
            }
        }

        Ytracers[inertIndex] = scalar(1) - Yt;
        Ytracers[inertIndex].max(0.0);
    }
