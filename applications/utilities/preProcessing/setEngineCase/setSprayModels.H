    {
        dictionary injectionDataDict(engineSetup.subDict("injectionData"));       
        Switch setLiquidProperties(false);
        if(engineSetup.found("setLiquidProperties"))
        {
            setLiquidProperties = Switch(engineSetup.lookup("setLiquidProperties"));
        }
        
        if(setLiquidProperties)
        {
            /*
            wordList liquidSpecies(injectionDataDict.lookup("liquidSpecies"));
            scalarField Y(injectionDataDict.lookup("liquidSpeciesMassFractions"));
            wordList fuelProperties(injectionDataDict.lookup("liquidFuelProperties"));
            
            if(liquidSpecies.size() != Y.size())
            {
                FatalError << "Size of liquid species must be the same of its mass fractions" << abort(FatalError);
            }

            if(liquidSpecies.size() != fuelProperties.size())
            {
                FatalError << "Size of liquid species must be the same of its properties" << abort(FatalError);
            }
            
            if(mag(1.0 - sum(Y)) > 1e-6)
            {
                FatalError << "Sum of liquid fuel mass fractions must be 1" << abort(FatalError);
            }


            fileName path = args.globalCaseName(); 
            OFstream liquidList = path/"liquids"/"liquidFuelList";

            forAll(liquidSpecies, liqui)
            {
                liquidList << liquidSpecies[liqui] << token::SPACE << Y[liqui] << ";" << endl;
            }

            OFstream activeLiquids = path/"liquids"/"activeLiquids";
            
            activeLiquids << "activeLiquids" << token::SPACE << "(" << endl;
            forAll(liquidSpecies, liqui)
            {
                activeLiquids << liquidSpecies[liqui] << endl;
            }            
            activeLiquids << ");" << endl;
            
            OFstream liquidThermoProps = path/"liquids"/"liquidThermoProperties";
            
            forAll(liquidSpecies, liqui)
            {
                if(liquidSpecies[liqui] == fuelProperties[liqui])
                {
                    liquidThermoProps << liquidSpecies[liqui] << ";" << endl;
                }
                else
                {
                    liquidThermoProps << liquidSpecies[liqui] << endl;
                    liquidThermoProps << "{" << endl;
                    liquidThermoProps << "type" << token::SPACE << fuelProperties[liqui]  << endl;
                    liquidThermoProps << "}" << endl;
                }
            }      
            */      

            IOdictionary thermophysicalProperties
            (
                IOobject
                (
                    "thermophysicalProperties",
                    caseRunTime.constant(),
                    caseRunTime,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE,
                    false
                )
            );
            
            thermophysicalProperties.remove("liquids");            

            thermophysicalProperties.regIOobject::write();                                                        
            

        }
    }
    
    Switch setSprayModels(false);
    
    if(engineSetup.found("setSpraySubModels"))
    {
        setSprayModels = Switch(engineSetup.lookup("setSpraySubModels"));
    }
    
    if(setSprayModels)
    {
    
        dictionary spraySubModelsDict(engineSetup.subDict("spraySubModels"));
        
        wordList subModelNames(0);
        subModelNames.append("atomizationModel");
        subModelNames.append("breakupModel");
        subModelNames.append("dispersionModel");
        subModelNames.append("patchInteractionModel");
        subModelNames.append("stochasticCollisionModel");
        subModelNames.append("phaseChangeModel");
        subModelNames.append("heatTransferModel");
        
        forAll(subModelNames, i)
        {

            if(spraySubModelsDict.found(subModelNames[i]))
            {
                               
                word subModelType = spraySubModelsDict.lookup(subModelNames[i]);

                dictionary subModelCoeffs(spraySubModelsDict.subDict(subModelType+"Coeffs"));
                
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
                
                dictionary subModelDict(sprayCloudProperties.subDict("subModels"));
                sprayCloudProperties.remove("subModels");
                {
                    subModelDict.remove(subModelNames[i]);
                    subModelDict.add(subModelNames[i], subModelType);                    

                    subModelDict.remove(subModelType+"Coeffs");

                    word subModelName = subModelType+"Coeffs";
                    subModelDict.add(subModelName, subModelCoeffs);

                }
                sprayCloudProperties.add("subModels", subModelDict);

                sprayCloudProperties.regIOobject::write();        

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
        
        scalarField dInnerValues(injectionDataDict.lookup("dInnerValues"));
        scalarField dOuterValues(injectionDataDict.lookup("dOuterValues"));

        scalarField CdValues(injectionDataDict.lookup("CdValues"));
        scalarField hydraulicDelayValues(injectionDataDict.lookup("hydraulicDelayValues"));
        scalar temperature(readScalar(injectionDataDict.lookup("temperature")));
        
        scalarField injectedMass(injectionDataDict.lookup("massValues"));
        scalarField parcelsPerSecond(injectionDataDict.lookup("parcelsPerSecond"));

        scalarField thetaInnerValues(injectionDataDict.lookup("thetaInnerValues"));
        scalarField thetaOuterValues(injectionDataDict.lookup("thetaOuterValues"));

        word distributionType(injectionDataDict.lookup("distributionType"));
        
        scalarField minDDistValues(injectionDataDict.lookupOrDefault("minDDistValues", scalarField(0)));
        scalarField maxDDistValues(injectionDataDict.lookupOrDefault("maxDDistValues", scalarField(0)));
        scalarField dDistValues(injectionDataDict.lookupOrDefault("dDistValues", scalarField(0)));
        scalarField nDistValues(injectionDataDict.lookupOrDefault("nDistValues", scalarField(0)));

        scalarField dMinUniformValues(injectionDataDict.lookupOrDefault("dMinUniformValues", dOuterValues));
        scalarField dMaxUniformValues(injectionDataDict.lookupOrDefault("dMaxUniformValues", dOuterValues));        

        if
        (
            distributionType != "uniform" && 
            (
                minDDistValues.size() != nInjections
                ||
                maxDDistValues.size() != nInjections
                ||
                dDistValues.size() != nInjections
                ||
                nDistValues.size() != nInjections
            )                  
        )
        {
             FatalError << "non uniform distribution size requires non-zero entries for minDDistValues, maxDDistValues, dDistValues, nDistValues: " 
             << nl << "minDDistValues.size() = " << minDDistValues.size() 
             << nl << "maxDDistValues.size() = " << maxDDistValues.size() 
             << nl << "dDistValues.size() = " << dDistValues.size() 
             << nl << "nDistValues.size() = " << nDistValues.size()              
             << abort(FatalError);     
        }
                            
        
        Switch correctInjectedMassWithLHV(false);
        scalar refLHV = 1.0;
        scalar curLHV = 1.0;
        
        if(injectionDataDict.found("correctInjectedMassWithLHV"))
        {
            correctInjectedMassWithLHV = Switch(injectionDataDict.lookup("correctInjectedMassWithLHV"));
            refLHV = readScalar(injectionDataDict.lookup("refLHV"));
            curLHV = readScalar(injectionDataDict.lookup("curLHV"));
        }
        
        
        scalar massRatio = refLHV/curLHV;

        if(correctInjectedMassWithLHV)
        {    
            Info << "Injected fuel mass will be corrected by: " << massRatio << endl;
        }

        PtrList<List<Tuple2<scalar,scalar> > > injectedMassFlowRates(nInjections);
        
        forAll(injectedMassFlowRates, inji)
        {
            injectedMassFlowRates.set
            (
                inji,
                new List<Tuple2<scalar,scalar> >(injectionDataDict.lookup("massFlowRate"+Foam::name(inji)))
            );
        }
        
        List<Tuple2<scalar,scalar> > injList(0);
        
        forAll(injectedMassFlowRates[0], vali)
        {
            injList.append(Tuple2<scalar,scalar>(injectedMassFlowRates[0][vali].first(),injectedMassFlowRates[0][vali].second()));    
        }
        
        Info << "injList = " << injList << endl;
        
        Function1s::Table<scalar> injTable
        (
            "table",
            Function1s::tableBase::boundsHandling::clamp,
            linearInterpolationWeights::typeName,
            injList
        );
        
       // Info << "injTable = " << injTable << endl;
     
        /*
        
        OStringStream os;
    
        os << token::BEGIN_LIST << Foam::name(0.0) << token::SPACE << Foam::name(2.0) << token::END_LIST << token::NL;
    
        Info << "os 1 = " << IStringStream(os.str()) << endl;
        Info << "os 2 = " << os.str() << endl;
        Info << "os 3 = " << os << endl;
        */
       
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

            if(correctInjectedMassWithLHV)
            {    
                Info << "Correcting injected mass from: " << injectedMass[inji]*1e6 << "mg to " << injectedMass[inji]*massRatio*1e6 << " mg" << endl;
            }
            
            injectorTypeProps.add("massTotal", injectedMass[inji]*massRatio);

            injectorTypeProps.add("parcelBasisType", "mass");
            injectorTypeProps.add("injectionMethod", "disc");
            injectorTypeProps.add("flowType", "flowRateAndDischarge");

            injectorTypeProps.add("dInner", dInnerValues[inji]);
            injectorTypeProps.add("dOuter", dOuterValues[inji]);
    
            if(correctInjectedMassWithLHV)
            {
                injectorTypeProps.add("correctInjectedMassWithLHV", correctInjectedMassWithLHV);
                injectorTypeProps.add("refLHV", refLHV);
                injectorTypeProps.add("curLHV", curLHV);
            }
            
            label injMassSize =  injectedMassFlowRates[inji].size(); 
            Tuple2<scalar, scalar> injFirst = injectedMassFlowRates[inji][0];
            Tuple2<scalar, scalar> injLast = injectedMassFlowRates[inji][injMassSize - 1];
            
            scalar injDuration = injectedMassFlowRates[inji][injMassSize - 1].first() - injectedMassFlowRates[inji][0].first();
            
            //Info << "injectedMassFlowRates = " << injectedMassFlowRates[inji] << endl;
            //Info << "duration is " << injDuration << endl;

            injectorTypeProps.add("duration", injDuration);
            
            injectorTypeProps.add("flowRateProfile", injectedMassFlowRates[inji]);
            
            //injectorTypeProps.add("flowRateProfile", injTable);

            injectorTypeProps.add("position", positions[inji]);
            injectorTypeProps.add("direction", directions[inji]);

            injectorTypeProps.add("parcelsPerSecond", parcelsPerSecond[inji]);
            injectorTypeProps.add("Cd", CdValues[inji]*massRatio);

            injectorTypeProps.add("thetaInner", thetaInnerValues[inji]);
            injectorTypeProps.add("thetaOuter", thetaOuterValues[inji]);

            // add distribution model
            dictionary distributionModelData;
            distributionModelData.add("type", distributionType);
            if(distributionType == "uniform")
            {
                dictionary uniformDistributionDict;
                
                uniformDistributionDict.add("minValue", dMinUniformValues[inji]);
                uniformDistributionDict.add("maxValue", dMaxUniformValues[inji]);

                distributionModelData.add("uniformDistribution", uniformDistributionDict);
                
            }            

            if(distributionType == "RosinRammler")
            {
                dictionary rrDistributionDict;
                
                rrDistributionDict.add("minValue", minDDistValues[inji]);
                rrDistributionDict.add("maxValue", maxDDistValues[inji]);
                rrDistributionDict.add("d", dDistValues[inji]);
                rrDistributionDict.add("n", nDistValues[inji]);

                distributionModelData.add("RosinRammlerDistribution", rrDistributionDict);
                
            }            

            injectorTypeProps.add("sizeDistribution", distributionModelData);

            injectorDicts.add(injectorTypeName, injectorTypeProps);
            
            
        }                
               
        subModelsDict.add("injectionModels", injectorDicts);
        
        sprayCloudProperties.add("subModels", subModelsDict);
        sprayCloudProperties.regIOobject::write();     
        
        // modify the sprayCloudProperties dictionary to add the table entry to the flow rate profile
        
        if(setInjectionData)
        {            
            fileName sprayDict =   args.path()/caseName/"constant/sprayCloudProperties";                          
            string addTableEntry = "sed -i 's/flowRateProfile/flowRateProfile table/g' " + sprayDict;
            label iRun0 = runCommand(addTableEntry, test);
        }
        
    }        
    

    

