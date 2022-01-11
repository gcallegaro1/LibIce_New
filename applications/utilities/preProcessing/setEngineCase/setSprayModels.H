    Switch setSprayModels(false);
    
    /*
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
    */
    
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
        
        scalarField dInner(injectionDataDict.lookup("dInnerValues"));
        scalarField dOuter(injectionDataDict.lookup("dOuterValues"));

        scalarField CdValues(injectionDataDict.lookup("CdValues"));
        scalarField hydraulicDelayValues(injectionDataDict.lookup("hydraulicDelayValues"));
        scalar temperature(readScalar(injectionDataDict.lookup("temperature")));
        
        scalarField injectedMass(injectionDataDict.lookup("massValues"));
        scalarField parcelsPerSecond(injectionDataDict.lookup("parcelsPerSecond"));

        scalarField thetaInnerValues(injectionDataDict.lookup("thetaInnerValues"));
        scalarField thetaOuterValues(injectionDataDict.lookup("thetaOuterValues"));
        
        wordList liquidSpecies(injectionDataDict.lookup("liquidSpecies"));
        scalarField Y(injectionDataDict.lookup("liquidSpeciesMassFractions"));
        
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
        
        IOdictionary sprayCloudProperties
        (
            IOobject
            (
                "sprayCloudProperties",
                caseRunTime.constant(),
                caseRunTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );
        
        dictionary subModelsDict(sprayCloudProperties.subDict("subModels"));
        dictionary injectionModels(subModelsDict.subDict("injectionModels"));
        
        subModelsDict.remove("injectionModels");
        
        sprayCloudProperties.remove("subModels");
                
        dictionary injectorDicts;
        //PtrList<dictionary> injectorDictionaries(nInjections);
        
        for(label inji = 0; inji < nInjections; inji++)
        {
            //injectorDictionaries.set(inji, new dictionary());
            //injectorDictionaries[inji].add("injectorType", injectorType);
            
            //dictionary injectorTypeProps;    
            //word injectorTypeName = injectorType+"Coeffs";

            dictionary injectorTypeProps;    
            word injectorTypeName = "injection" + Foam::name(inji);

            injectorTypeProps.add("type", injectorType);                       
            injectorTypeProps.add("SOI", SOIValues[inji]);
            injectorTypeProps.add("massTotal", injectedMass[inji]);

            injectorTypeProps.add("parcelBasisType", "mass");
            injectorTypeProps.add("injectionMethod", "disc");
            injectorTypeProps.add("flowType", "flowRateAndDischarge");

            injectorTypeProps.add("dInner", dInnerValues[inji]);
            injectorTypeProps.add("dOuter", dOuterValues[inji]);


            injectorTypeProps.add("position", positions[inji]);
            injectorTypeProps.add("direction", directions[inji]);
            //injectorTypeProps.add("Cd", Cd);
    
            if(correctInjectedMassWithLHV)
            {
                injectorTypeProps.add("correctInjectedMassWithLHV", correctInjectedMassWithLHV);
                injectorTypeProps.add("refLHV", refLHV);
                injectorTypeProps.add("curLHV", curLHV);
            }
            
            injectorTypeProps.add("massFlowRateProfile", injectedMassFlowRates[inji]);

            injectorDicts.add(injectorTypeName, injectorTypeProps);
            
            /*
            injectorDictionaries.set
            (
                inji,
                new dictionary(injectorTypeName, injectorTypeProps)
            );
            */
            
            /*            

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
            */
        }
        
        //injectorProperties.add("", injectorDictionaries);

        //injectorProperties.regIOobject::write();        
        subModelsDict.add("injectionModel", injectorDicts);
        
        sprayCloudProperties.add("subModels", subModelsDict);
        sprayCloudProperties.regIOobject::write();                

    }        
    

    

