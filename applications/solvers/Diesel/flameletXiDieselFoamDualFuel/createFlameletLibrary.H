    IOdictionary chemistryProperties
    (
        IOobject
        (
            "chemistryProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );


    IOdictionary tableGenDict
    (
        IOobject
        (
            "chemistryTableProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );
    
    volScalarField c
    (
        IOobject
        (
            "c",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        Ydefault
    );

    Info << "c max after READ " << max(c).value() << endl;
    Info << "c min after READ" << min(c).value() << endl;

    volScalarField YI
    (
        IOobject
        (
            "YI",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        Ydefault
    );


    Info << "c.name() = " << c.name() << endl;

    volScalarField c2
    (
        IOobject
        (
            "c2",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        Ydefault
    );

    volScalarField cMax
    (
        IOobject
        (
            "cMax",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        Ydefault
    );

    fields.add(c);
    //fields.add(c2);

    Info << "c2.name() = " << c2.name() << endl;

    volScalarField maxZ2Fuel1 = ZFuel1 * (1. - ZFuel1);
    
    volScalarField maxZ2Fuel2 = ZFuel2 * (1. - ZFuel2);

    forAll(maxZ2Fuel1, celli)
    {
        maxZ2Fuel1[celli] = max(maxZ2Fuel1[celli], VSMALL);
    }
    
    forAll(maxZ2Fuel2, celli)
    {
        maxZ2Fuel2[celli] = max(maxZ2Fuel2[celli], VSMALL);
    }

    Info << "max Z2" << endl;

    volScalarField maxC2 = c * (1. - c);

    forAll(maxC2, celli)
    {
        maxC2[celli] = max(maxC2[celli], VSMALL);
    }

    forAll(maxC2.boundaryField(), patchi)
    {
        forAll(maxC2.boundaryField()[patchi], facei)
        {
            maxC2.boundaryFieldRef()[patchi][facei] = max(maxC2.boundaryFieldRef()[patchi][facei], VSMALL);
            maxZ2Fuel1.boundaryFieldRef()[patchi][facei] = max(maxZ2Fuel1.boundaryFieldRef()[patchi][facei], VSMALL);
            maxZ2Fuel2.boundaryFieldRef()[patchi][facei] = max(maxZ2Fuel2.boundaryFieldRef()[patchi][facei], VSMALL);
        }
    }

    Info << "max C2" << endl;

    segZ2Fuel1 = Z2Fuel1 / maxZ2Fuel1;
    Info << "sZ2Fuel1" << endl;
    segZ2Fuel2 = Z2Fuel2 / maxZ2Fuel2;
    Info << "sZ2Fuel2" << endl;
    segC2 = c2 / maxC2;
    Info << "sC2" << endl;


    volScalarField ShSource
    (
        IOobject
        (
            "ShSource",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimEnergy*dimDensity/dimTime, 0.0)
    );

    autoPtr<flameletCombustionLibrary> flamelets
    (
        flameletCombustionLibrary::New
        (
            tableGenDict,
            runTime
        )
    );

    PtrList<volScalarField> Youtput(flamelets().outputSpecies().size());

    forAll(Youtput, i)
    {
        Youtput.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    "Youtput"+flamelets().outputSpecies()[i],
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar("zero", dimless, 0.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );

    }

    dictionary fuelComposition(chemistryProperties.subDict("fuelComposition"));
    wordList fuelNames(fuelComposition.lookup("fuelNames"));

    flamelets->setIndexes(Y, fuelNames);

    volScalarField fluxCMax
    (
        IOobject
        (
            "fluxCMax",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimDensity/dimTime, 0.0)
    );

    volScalarField diffCMax
    (
        IOobject
        (
            "diffCMax",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimDensity/dimTime, 0.0)
    );

    volScalarField dcMaxdt
    (
        IOobject
        (
            "dcMaxdt",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimDensity/dimTime, 0.0)
    );


    volScalarField tauConv
    (
        IOobject
        (
            "tauConv",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimTime, 0.0)
    );

    volScalarField tauTurb
    (
        IOobject
        (
            "tauTurb",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimTime, 0.0)
    );


   volScalarField sdrFromZ
    (
        IOobject
        (
            "sdrFromZ",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        2.0 * turbulence->muEff() * magSqr(fvc::grad(Z))
    );
   
   
   
   
   
    volScalarField sdrFromZFuel1
    (
        IOobject
        (
            "sdrFromZFuel1",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        2.0 * turbulence->muEff() * magSqr(fvc::grad(ZFuel1))
    );
    
    volScalarField sdrFromZFuel2
    (
        IOobject
        (
            "sdrFromZFuel2",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        2.0 * turbulence->muEff() * magSqr(fvc::grad(ZFuel2))
    );


    word progressVariableType(chemistryProperties.lookup("progressVariableType"));
    dictionary progressVariableSubDict(chemistryProperties.subDict(progressVariableType+"Coeffs"));

    wordList pvSpecies(progressVariableSubDict.lookup("speciesNames"));
    scalarField pvCoeffs(progressVariableSubDict.lookup("coefficients"));

    labelList pvSpeciesIndexes(pvSpecies.size(), -1);
    forAll(pvSpeciesIndexes, kk)
    {
        forAll(Y, ns)
        {
            if(Y[ns].name() == pvSpecies[kk])
            {
                pvSpeciesIndexes[kk] = ns;
            }
        }
    }


    word whatToTabulate("species");
    dictionary progressVariableDict(chemistryProperties.subDict(progressVariableType+"Coeffs"));

    if(progressVariableDict.found("whatToTabulate"))
    {
        whatToTabulate = word(progressVariableDict.lookup("whatToTabulate"));
    }

    if(whatToTabulate == "species")
    {
        Info << "progress variable based on chemical species will be tabulated" << endl;
    }
    else if(whatToTabulate == "sensibleEnthalpy")
    {
        Info << "progress variable based on sensible enthalpy will be tabulated" << endl;
    }
    else if(whatToTabulate == "h298")
    {
        Info << "progress variable based on enthalpy at 298 K will be tabulated" << endl;
    }
    else
    {
        FatalErrorIn("Tabulation based on ") << whatToTabulate << " is not possible, valid entries are "
        << "\n" << "species"
        << "\n" << "sensibleEnthalpy"
        << "\n" << "h298" << abort(FatalError);
    }

/*
    word flameletLibraryName(chemistry.lookup("flameletCombustionLibraryType"));
    dictionary libraryDict(chemistry.subDict("flameletCombustionLibraryType"));

    scalar tMinForCMax = 0;
    if(libraryDict.found("tMinForCMax"))
    {
        tMinForCMax = (readScalar(libraryDict.lookup("tMinForCMax")));
    }
*/

    volScalarField TFromMixingLine
    (
        IOobject
        (
            "TFromMixingLine",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        T
    );

    Switch computeMixingLine(false);
    scalar tFuelMixingLine = 0;
    scalar tAirMixingLine = T.weightedAverage(mesh.V()).value();

    scalar initO2 = composition.Y("O2").weightedAverage(mesh.V()).value();
    scalar initCO2 = composition.Y("CO2").weightedAverage(mesh.V()).value();
    scalar initH2O = composition.Y("H2O").weightedAverage(mesh.V()).value();
    scalar initN2 = 1.0 - initO2 - initCO2 - initH2O;


    Switch useNormalizedC(false);

    
    if(tableGenDict.found("useNormalizedC"))
    {
        useNormalizedC = Switch(tableGenDict.lookup("useNormalizedC"));
    }

    Switch computePVS(true);

    if(tableGenDict.found("computePVS"))
    {
        computePVS = Switch(tableGenDict.lookup("computePVS"));
    }


    Switch solveForC2(false);


    if(tableGenDict.found("solveForC2"))
    {
        solveForC2 = Switch(tableGenDict.lookup("solveForC2"));
    }


    Switch limitPVSourceWithDelay(false);
    if(tableGenDict.found("limitPVSourceWithDelay"))
    {
        limitPVSourceWithDelay = Switch(tableGenDict.lookup("limitPVSourceWithDelay"));
    }

    scalar minYIForIgnition = 0.0;
    if(tableGenDict.found("minYIForIgnition"))
    {
        minYIForIgnition = readScalar(tableGenDict.lookup("minYIForIgnition"));
    }

    scalar zMinForPv = 1e-6;
    if(tableGenDict.found("zMinForPv"))
    {
        zMinForPv = readScalar(tableGenDict.lookup("zMinForPv"));
    }

    scalar zMinForComposition(0.0);
    if(tableGenDict.found("zMinForComposition"))
    {
        zMinForComposition = readScalar(tableGenDict.lookup("zMinForComposition"));
    }

    scalar zMaxForComposition(1.0);
    if(tableGenDict.found("zMaxForComposition"))
    {
        zMaxForComposition = readScalar(tableGenDict.lookup("zMaxForComposition"));
    }


    Switch limitDiffusionForPV(false);
    if(tableGenDict.found("limitDiffusionForPV"))
    {
        limitDiffusionForPV = Switch(tableGenDict.lookup("limitDiffusionForPV"));
    }

    scalar minYForComposition(VSMALL);
    if(tableGenDict.found("minYForComposition"))
    {
        minYForComposition = readScalar(tableGenDict.lookup("minYForComposition"));
    }

    word fieldNameForPvSource("normalizedCForRR");
    
    if(tableGenDict.found("fieldNameForPvSource"))
    {
        fieldNameForPvSource = word(tableGenDict.lookup("fieldNameForPvSource"));
    }
    
    word TempNameForPvSource("Tu");

    if(tableGenDict.found("TempNameForPvSource"))
    {
        TempNameForPvSource = word(tableGenDict.lookup("TempNameForPvSource"));
    }

    Switch updateCAfterNormalization(false);
    if(tableGenDict.found("updateCAfterNormalization"))
    {
        updateCAfterNormalization = Switch(tableGenDict.lookup("updateCAfterNormalization"));
    }


/*
    Switch limitIgnitionWithChi(false);
    scalar ChiIgnition = 0.0;

    if(tableGenDict.found("limitIgnitionWithChi"))
    {
        limitIgnitionWithChi = Switch(tableGenDict.lookup("limitIgnitionWithChi"));
        ChiIgnition = readScalar(tableGenDict.lookup("ChiIgnition"));
    }
*/

/*
    Switch limitIgnitionRange = false;
    scalar minZIgnitionRange = flamelets->ZMinForLibrary();
    scalar maxZIgnitionRange = flamelets->ZMaxForLibrary();
    scalar minCOutOfIgnitionRange = 0.0;

    if(tableGenDict.found("limitIgnitionRange"))
    {
        limitIgnitionRange = Switch(tableGenDict.lookup("limitIgnitionRange"));
        minZIgnitionRange = readScalar(tableGenDict.lookup("minZIgnitionRange"));
        maxZIgnitionRange = readScalar(tableGenDict.lookup("maxZIgnitionRange"));
        minCOutOfIgnitionRange = readScalar(tableGenDict.lookup("minCOutOfIgnitionRange"));
    }
*/

    word fuel1Name(tableGenDict.lookup("fuel1Name"));
    word fuel2Name(tableGenDict.lookup("fuel2Name"));
    
    label fuel1Index = -1;
    label fuel2Index = -1;
    
    forAll(Y, ns)
    {
        if(Y[ns].name() == fuel1Name)
        {
            fuel1Index = ns;
        }
        if(Y[ns].name() == fuel2Name)
        {
            fuel2Index = ns;
        }
    }
    
    if(fuel1Index == -1)
    {
        FatalErrorIn("Not found ") << fuel1Name << " in mechanism" << abort(FatalError);
    }
    if(fuel2Index == -1)
    {
        FatalErrorIn("Not found ") << fuel2Name << " in mechanism" << abort(FatalError);
    }
    
  /* if(fuelIndexes_[1]!=fuel1Index)
    {
        FatalErrorIn("Fuel are not the same") << abort(FatalError);
    }
  */  

    scalar cZ2ForC = 1;
    if(tableGenDict.found("cZ2ForC"))
    {
        cZ2ForC = readScalar(tableGenDict.lookup("cZ2ForC"));
    }

    scalar dpdtAv = dpdt.weightedAverage(mesh.V()).value();
    scalar pAv = p.weightedAverage(mesh.V()).value();
    
    Info << "fuel1Index index is = " << fuel1Index << " for " << fuel1Name << endl;
    Info << "fuel2Index index is = " << fuel2Index << " for " << fuel2Name << endl; 


