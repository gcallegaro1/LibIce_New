    Switch initialize(engineSetup.lookup("initializeSpeciesTemperature"));
    
    if(initialize)
    {

        dictionary initialConditions(engineSetup.subDict("initialConditions"));        
        
        scalar yO2init(readScalar(initialConditions.lookup("O2")));        
        scalar yCO2init(readScalar(initialConditions.lookup("CO2")));        
        scalar yH2Oinit(readScalar(initialConditions.lookup("H2O")));                

        scalar pinit(readScalar(initialConditions.lookup("p0Cyl")));                
        scalar tinit(readScalar(initialConditions.lookup("T0Cyl")));                
        
        wordList otherSpecies(0);
        scalarField otherSpeciesMassFractions(0);
        
        
        if(initialConditions.found("otherSpecies"))
        {
            otherSpecies = wordList(initialConditions.lookup("otherSpecies"));
            otherSpeciesMassFractions = scalarField(initialConditions.lookup("otherSpeciesMassFractions"));
        }

        scalar TPiston = readScalar(initialConditions.lookup("TPiston"));
        scalar TLiner = readScalar(initialConditions.lookup("TLiner"));
        scalar TCylinderHead = readScalar(initialConditions.lookup("TCylinderHead"));
        
        wordList otherBoundaries(0);
        scalarField otherBoundaryTemperatures(0);
        
        if(initialConditions.found("otherBoundaries"))
        {
            otherBoundaries = wordList(initialConditions.lookup("otherBoundaries"));
            otherBoundaryTemperatures = scalarField(initialConditions.lookup("otherBoundaryTemperatures"));
        }
        
        string setClosedValveCmd = "setClosedValveCase -case " + caseName 
                                        + " -initialize " 
                                        + " -O2 " + Foam::name(yO2init)
                                        + " -CO2 " + Foam::name(yCO2init)
                                        + " -H2O " + Foam::name(yH2Oinit)
                                        + " -p0IVC " + Foam::name(pinit)
                                        + " -T0IVC " + Foam::name(tinit)
                                        + " -TPiston " + Foam::name(TPiston)
                                        + " -TLiner " + Foam::name(TLiner)
                                        + " -TCylinderHead " + Foam::name(TCylinderHead);
        
        if(initialConditions.found("otherSpecies"))
        {
            setClosedValveCmd += " -otherSpecies '( ";
            forAll(otherSpecies, oi)
            {
                setClosedValveCmd +=  otherSpecies[oi] + " ";
            }
            setClosedValveCmd += " )' ";

            setClosedValveCmd += " -otherSpeciesMassFractions '( ";
            forAll(otherSpecies, oi)
            {
                setClosedValveCmd +=  Foam::name(otherSpeciesMassFractions[oi]) + " ";
            }
            setClosedValveCmd += " )' ";
        }                                        

        // Set scalar fields
        if(initialConditions.found("otherScalarFields"))
        {
            Info << "Setting additional scalar fields" << endl;
            List<Tuple2<word,scalar>> fieldsToSet(initialConditions.lookup("otherScalarFields"));
            
            // Create time
            Time caseRunTime
            (
                Time::controlDictName,
                args.path(),
                caseNamePath
            );

            // Create the mesh
            Foam::fvMesh mesh
            (
                Foam::IOobject
                (
                    Foam::fvMesh::defaultRegion,
                    caseRunTime.timeName(),
                    caseRunTime,
                    Foam::IOobject::MUST_READ
                )
            );

            forAll(fieldsToSet, ii)
            {
                Info << fieldsToSet[ii] << endl;
                volScalarField field
                (
                    IOobject
                    (
                        fieldsToSet[ii].first(),
                        caseRunTime.timeName(),
                        mesh,
                        IOobject::MUST_READ,
                        IOobject::NO_WRITE
                    ),
                    mesh
                );

                // Set internal field
                field = fieldsToSet[ii].second();

                // Set boundary field
                forAll(field.boundaryField(), patchi)
                {
                    forAll(field.boundaryField()[patchi], facei)
                    {
                        field.boundaryFieldRef()[patchi][facei] = fieldsToSet[ii].second();
                    }
                }
            
                field.write();
            }
        }

        // Set vector fields
        if(initialConditions.found("otherVectorFields"))
        {
            Info << "Setting additional vector fields" << endl;
            List<Tuple2<word,vector>> fieldsToSet(initialConditions.lookup("otherVectorFields"));
            
            // Create time
            Time caseRunTime
            (
                Time::controlDictName,
                args.path(),
                caseNamePath
            );

            // Create the mesh
            Foam::fvMesh mesh
            (
                Foam::IOobject
                (
                    Foam::fvMesh::defaultRegion,
                    caseRunTime.timeName(),
                    caseRunTime,
                    Foam::IOobject::MUST_READ
                )
            );

            forAll(fieldsToSet, ii)
            {
                Info << fieldsToSet[ii] << endl;

                volVectorField field
                (
                    IOobject
                    (
                        fieldsToSet[ii].first(),
                        caseRunTime.timeName(),
                        mesh,
                        IOobject::MUST_READ,
                        IOobject::NO_WRITE
                    ),
                    mesh
                );

                // Set internal field
                field = fieldsToSet[ii].second();

                // Set boundary field
                forAll(field.boundaryField(), patchi)
                {
                    forAll(field.boundaryField()[patchi], facei)
                    {
                        field.boundaryFieldRef()[patchi][facei] = fieldsToSet[ii].second();
                    }
                }

                field.write();
            }
        }

        if(initialConditions.found("otherBoundaries"))
        {
            setClosedValveCmd += " -otherBoundaries '( ";
            forAll(otherBoundaries, oi)
            {
                setClosedValveCmd +=  otherBoundaries[oi] + " ";
            }
            setClosedValveCmd += " )' ";

            setClosedValveCmd += " -otherBoundaryTemperatures '( ";
            forAll(otherBoundaries, oi)
            {
                setClosedValveCmd +=  Foam::name(otherBoundaryTemperatures[oi]) + " ";
            }
            setClosedValveCmd += " )' ";
        }                              
        
        if(initialConditions.found("heatTransferModel"))
        {
            word heatTransferModelType = initialConditions.lookup("heatTransferModel");
            setClosedValveCmd += " -heatTransferModel ";
            setClosedValveCmd += heatTransferModelType;            
        }
        
        setClosedValveCmd += " > " + caseName + ".setConditions.log";        
        logFileNames.append(caseName + ".setConditions.log");
        
        label iRun0 = runCommand(setClosedValveCmd, test);
    }
