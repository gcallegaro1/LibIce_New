
    Info << "Y = " << Y[0].size() << ", Youtput = " << Youtput[0].size() 
            << ", Z = " << Z.size() << ", segZ2 = " << segZ2.size()
            << ", c = " << c.size() << ", segC2 = " << segC2.size()
            << ", Chi = " << Chi.size() << ", Tu = " << Tu.size()
            << ", p = " << p.size() << endl;

    volScalarField cCut = c;
    volScalarField tuCut = Tu;

    forAll(tuCut, celli)
    {
        tuCut[celli] = max(Tu[celli], flamelets->tMinForLibrary());
    }

    volScalarField TuMax("TuMax", Tu);
    volScalarField pCut("pCut", p);

    Info << "segZ2 max = " << max(segZ2).value() << endl;
    Info << "segZ2 max = " << min(segZ2).value() << endl;

    cMax = flamelets->cMax
    (
        runTime.deltaTValue(),
        Z,
        segZ2,
        normalizedC,
        segC2,
        Chi,
        TuMax,
        pCut,
        ShSource
    );

    forAll(c, celli)
    {
        if(Z[celli] > 1e-5)
        {
//            normalizedC[celli] = max(0,(c[celli]-c0[celli])/(max(VSMALL, cMax[celli]-c0[celli])));
            //normalizedC[celli] = max(0,(c[celli]-c0[celli])/(max(VSMALL, cMax[celli]-c0[celli])));
            normalizedC[celli] = max(0,(c[celli])/(max(VSMALL, cMax[celli]-c0[celli])));
        }
        else
        {
            normalizedC[celli] = 0.0;
        }
    }
    
    Info << "max normalized c = " << max(normalizedC).value() << endl;
    Info << "min normalized c = " << min(normalizedC).value() << endl;
    
    if(fullCycleInit)
    {
        forAll(Y, i)
        {
            Info << Y[i].name() << ", PRE updateComp max = " << max(Y[i]).value() << ", PRE updateComp min = " << min(Y[i]).value() << endl;
        }
    }

    Info << "Z max = " << max(Z).value() << ", Z min = " << min(Z).value() << endl;
    
    flamelets->updateComposition
    (
        Y,
        Youtput,
        Z,
        0.0*segZ2,
        normalizedC,
        segC2,
        0.0*Chi,
        Tu,
        p
    );

    forAll(Y, i)
    {
        Info << Y[i].name() << ", PRE max = " << max(Y[i]).value() << ", PRE min = " << min(Y[i]).value() << endl;
    }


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

    flamelets->updateComposition
    (
        Ytracers,
        Yout,
        Z,
        segZ2,
        noC,
        segC2,
        Chi,
        Tu,
        p
    );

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
    
    if(fullCycleInit)
    {
        forAll(Ytracers, i)
        {
            Info << Ytracers[i].name() << ", max = " << max(Y[i]).value() << ", min = " << min(Y[i]).value() << endl;
        }
    }
