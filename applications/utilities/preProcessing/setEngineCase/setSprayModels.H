    Switch setSprayModels(false);
    
    if(engineSetup.found("setSpraySubModels"))
    {
        setSprayModels = Switch(engineSetup.lookup("setSpraySubModels"));
    }
    
    if(setSprayModels)
    {
    
        dictionary spraySubModelsDict(engineSetup.subDict("spraySubModels"));
        
        wordList subModelNames(0);
        subModelNames.append("injectorModel");
        subModelNames.append("atomizationModel");
        subModelNames.append("breakupModel");
        subModelNames.append("dispersionModel");
        subModelNames.append("wallModel");
        subModelNames.append("collisionModel");
        subModelNames.append("evaporationModel");
        subModelNames.append("dragModel");
        subModelNames.append("heatTransferModel");
        
        forAll(subModelNames, i)
        {

            if(spraySubModelsDict.found(subModelNames[i]))
            {
                
                Info << "Setting up " << subModelNames[i] << endl;
                
                word subModelType = spraySubModelsDict.lookup(subModelNames[i]);

                dictionary subModelCoeffs(spraySubModelsDict.subDict(subModelType+"Coeffs"));
                
                IOdictionary sprayProperties
                (
                    IOobject
                    (
                        "sprayProperties",
                        caseRunTime.constant(),
                        caseRunTime,
                        IOobject::MUST_READ,
                        IOobject::NO_WRITE,
                        false
                    )
                );

                {
                    sprayProperties.remove(subModelNames[i]);
                    sprayProperties.add(subModelNames[i], subModelType);                    

                    sprayProperties.remove(subModelType+"Coeffs");

                    word subModelName = subModelType+"Coeffs";
                    sprayProperties.add(subModelName, subModelCoeffs);

                }

                sprayProperties.regIOobject::write();        

            }
        
        }

    }    

    typedef VectorSpace<Vector<scalar>, scalar, 2> pair;    

    Switch setInjectionData(false);

    if(engineSetup.found("setInjectionData"))
    {
        setInjectionData = Switch(engineSetup.lookup("setInjectionData"));
    }
    
    if(setInjectionData)
    {
        dictionary injectionDataDict(engineSetup.subDict("injectionData"));       
        
        label nInjections(readLabel(injectionDataDict.lookup("nInjections")));
        word injectorType(injectionDataDict.lookup("injectorType"));

        vectorField positions(injectionDataDict.lookup("positions"));
        vectorField directions(injectionDataDict.lookup("injectorDirections"));
        
        scalarField SOIValues(injectionDataDict.lookup("SOIValues"));
        
        scalar diameter(readScalar(injectionDataDict.lookup("diameter")));
        scalar Cd(readScalar(injectionDataDict.lookup("Cd")));
        scalar hydraulicDelay(readScalar(injectionDataDict.lookup("hydraulicDelay")));
        scalar temperature(readScalar(injectionDataDict.lookup("temperature")));
        
        scalarField injectedMass(injectionDataDict.lookup("massValues"));
        scalarField parcels(injectionDataDict.lookup("parcels"));

        scalarField X(injectionDataDict.lookup("X"));
        
        Switch correctInjectedMassWithLHV(false);
        scalar refLHV = 1.0;
        scalar curLHV = 1.0;
        
        if(injectionDataDict.found("correctInjectedMassWithLHV"))
        {
            correctInjectedMassWithLHV = Switch(injectionDataDict.lookup("correctInjectedMassWithLHV"));
            refLHV = readScalar(injectionDataDict.lookup("refLHV"));
            curLHV = readScalar(injectionDataDict.lookup("curLHV"));
        }

        PtrList<List<pair> > injectedMassFlowRates(nInjections);
        
        forAll(injectedMassFlowRates, inji)
        {
            injectedMassFlowRates.set
            (
                inji,
                new List<pair>(injectionDataDict.lookup("massFlowRate"+Foam::name(inji)))
            );
        }
        

        IOdictionary injectorProperties
        (
            IOobject
            (
                "injectorProperties",
                caseRunTime.constant(),
                caseRunTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );
        

        PtrList<dictionary> injectorDictionaries(nInjections);
        
        forAll(injectorDictionaries, inji)
        {
            injectorDictionaries.set(inji, new dictionary());
            injectorDictionaries[inji].add("injectorType", injectorType);
            
            //dictionary injectorTypeProps;    
            //word injectorTypeName = injectorType+"Coeffs";

            dictionary injectorTypeProps;    
            word injectorTypeName = injectorType+"Props";


            

            injectorTypeProps.add("position", positions[inji]);
            injectorTypeProps.add("direction", directions[inji]);
            injectorTypeProps.add("SOI", SOIValues[inji]);
            injectorTypeProps.add("Cd", Cd);
            injectorTypeProps.add("X", X);
            
            injectorTypeProps.add("diameter", diameter);
            injectorTypeProps.add("hydraulicDelay", hydraulicDelay);
            injectorTypeProps.add("temperature", temperature);

            injectorTypeProps.add("nParcels", label(parcels[inji]));
            
            injectorTypeProps.add("mass", injectedMass[inji]);
            
            
            if(correctInjectedMassWithLHV)
            {
                injectorTypeProps.add("correctInjectedMassWithLHV", correctInjectedMassWithLHV);
                injectorTypeProps.add("refLHV", refLHV);
                injectorTypeProps.add("curLHV", curLHV);
            }
            
            injectorTypeProps.add("massFlowRateProfile", injectedMassFlowRates[inji]);

            injectorDictionaries[inji].add(injectorTypeName, injectorTypeProps);
        }
        
        injectorProperties.add("", injectorDictionaries);

        injectorProperties.regIOobject::write();        

    }        
        
    

