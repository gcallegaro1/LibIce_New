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
    
    Info << "c2.name() = " << c2.name() << endl;

    volScalarField ZFuel1
    (
        IOobject
        (
            "ZFuel1",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        Ydefault
    );

    fields.add(ZFuel1);
    
    volScalarField ZFuel2
    (
        IOobject
        (
            "ZFuel2",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        Ydefault
    );
    
    fields.add(ZFuel2);
    
    volScalarField ZFuel3
    (
        IOobject
        (
            "ZFuel3",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        Ydefault
    );
    
    fields.add(ZFuel3);

    volScalarField maxZ2 = Z * (1. - Z);

    forAll(maxZ2, celli)
    {
        maxZ2[celli] = max(maxZ2[celli], VSMALL);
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
            maxZ2.boundaryFieldRef()[patchi][facei] = max(maxZ2.boundaryFieldRef()[patchi][facei], VSMALL);//QZ, ref
        }
    }

    Info << "max C2" << endl;

    segZ2 = Z2 / maxZ2;
    Info << "sZ2" << endl;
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
    
//     autoPtr<flameletCombustionLibrary> flamelets
//     (
//         flameletCombustionLibrary::New
//         (
//             tableGenDict,
//             runTime
//         )
//     );

    // WARNING
    wordList fuel1Name(tableGenDict.lookup("fuel1Name")); // TODO change to wordList
    wordList fuel2Name(tableGenDict.lookup("fuel2Name"));
    wordList fuel3Name(tableGenDict.lookup("fuel3Name"));
    
    Info << "fuel1Name: " << fuel1Name << endl;
    Info << "fuel2Name: " << fuel2Name << endl;
    Info << "fuel3Name: " << fuel3Name << endl;
    
//     dualFuelFlameletCombustionLibrary flamelets(tableGenDict, fuel1Name, fuel2Name,  runTime);

    labelList fuel1Index(fuel1Name.size());
    labelList fuel2Index(fuel2Name.size()); // TODO label list
    labelList fuel3Index(fuel3Name.size());
    
    
    forAll(fuel1Index, f1i)
    {
        fuel1Index[f1i] = -1;
    }
    forAll(fuel2Index, f2i)
    {
        fuel2Index[f2i] = -1;
    }
    forAll(fuel3Index, f3i)
    {
        fuel3Index[f3i] = -1;
    }
    
    
    forAll(Y, ns)
    {
        forAll(fuel1Name, f1n)
        {
            if(Y[ns].name() == fuel1Name[f1n])
            {
                fuel1Index[f1n] = ns;
            }
        }
        forAll(fuel2Name, f2n)
        {
            if(Y[ns].name() == fuel2Name[f2n])
            {
                fuel2Index[f2n] = ns;
            }
        }
        forAll(fuel3Name, f3n)
        {
            if(Y[ns].name() == fuel3Name[f3n])
            {
                fuel3Index[f3n] = ns;
            }
        }
    }
    
    forAll(fuel1Index, f1i)
    {
        if(fuel1Index[f1i] == -1)
        {
            FatalErrorIn("Not found ") << fuel1Name[f1i] << " in mechanism" << abort(FatalError);
        }
    }
    forAll(fuel2Index, f2i)
    {
        if(fuel2Index[f2i] == -1)
        {
            FatalErrorIn("Not found ") << fuel2Name[f2i] << " in mechanism" << abort(FatalError);
        }
    }
    forAll(fuel3Index, f3i)
    {
        if(fuel3Index[f3i] == -1)
        {
            FatalErrorIn("Not found ") << fuel3Name[f3i] << " in mechanism" << abort(FatalError);
        }
    }
    
    Info << "fuel1Index index is = " << fuel1Index << " for " << fuel1Name << endl;
    Info << "fuel2Index index is = " << fuel2Index << " for " << fuel2Name << endl; 
    Info << "fuel3Index index is = " << fuel3Index << " for " << fuel3Name << endl;


/*
    autoPtr<flameletCombustionLibrary> flamelets
    (
        flameletCombustionLibrary::New
        (
            tableGenDict,
            runTime
        )
    );
*/
//     autoPtr<dualFuelFlameletCombustionLibrary> flamelets
//     (
//         dualFuelFlameletCombustionLibrary::New
//         (
//             tableGenDict, 
//             fuel1Name, 
//             fuel2Name,  
//             runTime
//         )
//     );
    
    tripleFuelFlameletCombustionLibrary flamelets(tableGenDict, fuel1Name, fuel2Name, fuel3Name, runTime);

    PtrList<volScalarField> Youtput(flamelets.outputSpecies().size());
//     PtrList<volScalarField> Youtput(flamelets().outputSpecies().size());

    forAll(Youtput, i)
    {
        Youtput.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
//                     "Youtput"+flamelets().outputSpecies()[i],
                    "Youtput"+flamelets.outputSpecies()[i],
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

//     dictionary fuelComposition(chemistryProperties.subDict("fuelComposition"));
//     wordList fuelNames(fuelComposition.lookup("fuelNames"));
    // OLD VERSION
    
//     dictionary fuelComposition(chemistryProperties.subDict("fuelComposition"));

    wordList fuelNames(fuel1Name.size()+fuel2Name.size()+fuel3Name.size());

    forAll(fuelNames, fn)
    {
        if(fn < fuel1Name.size())
        {
            fuelNames[fn] = fuel1Name[fn];
        }
        if(fn < fuel1Name.size() + fuel2Name.size() && fn >= fuel1Name.size()) // substitute with else if
        {
            fuelNames[fn] = fuel2Name[fn-fuel1Name.size()];
        }
        if(fn < fuelNames.size() && fn >= fuel1Name.size() + fuel2Name.size()) // substitute with else if
        {
            fuelNames[fn] = fuel3Name[fn-fuel1Name.size()-fuel2Name.size()];
        }
    }
//     fuelNames[0] = fuel1Name; // TODO da modificare
//     fuelNames[1] = fuel2Name;
    flamelets.setIndexes(Y, fuelNames); // TODO da modificare
    
//     flamelets->setIndexes(Y, fuelNames);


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
    
    scalar cZ2ForC = 1;
    if(tableGenDict.found("cZ2ForC"))
    {
        cZ2ForC = readScalar(tableGenDict.lookup("cZ2ForC"));
    }
    
    scalar dpdtAv = dpdt.weightedAverage(mesh.V()).value();
    scalar pAv = p.weightedAverage(mesh.V()).value();

