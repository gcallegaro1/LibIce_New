// Setting turbulence variables
if(!args.optionFound("noTurb"))
{
    fileName masterDir{args.rootPath() + "/" + args.caseName()};
    
    Info << "Setting turbulence fields." << endl;
    
    //Read dictionaries
    IOdictionary engineGeometry
    (
        IOobject
        (
            "engineGeometry",
         runTime.constant(),
         mesh,
         IOobject::MUST_READ_IF_MODIFIED,
         IOobject::NO_WRITE
        )
    );
    
    dictionary turbulenceDict{};
    if (engineGeometry.found("turbulenceDict"))
    {
        turbulenceDict = engineGeometry.subDict("turbulenceDict");
        Info << "turbulenceDict found:" << turbulenceDict << endl;
    }
    
    //Check if fields exist:
    Info << "Checking if turbulence fields already exist in directory: " << masterDir << "/" << runTime.timeName() << endl;
    //k
    bool kFound{false};
    Info << "    k:    ";
    if (isFile(masterDir + "/" + runTime.timeName() + "/k"))
    {
        Info << "found" << endl;
        kFound = true;
    }
    else
    {
        Info << "NOT found" << endl;
    }
    
    //epsilon
    bool epsilonFound{false};
    Info << "    epsilon:    ";
    if (isFile(masterDir + "/" + runTime.timeName() + "/epsilon"))
    {
        Info << "found" << endl;
        epsilonFound = true;
    }
    else
    {
        Info << "NOT found" << endl;
    }
    
    //omega
    bool omegaFound{false};
    Info << "    omega:    ";
    if (isFile(masterDir + "/" + runTime.timeName() + "/omega"))
    {
        Info << "found" << endl;
        omegaFound = true;
    }
    else
    {
        Info << "NOT found" << endl;
    }
    
    //Check if to be purged:
    if (turbulenceDict.lookupOrDefault<Switch>("purge", false))
    {
        Info << "Purging existing fields." << endl;
        
        if (kFound)
        {
            string removeField = "rm " + masterDir + "/" + runTime.timeName() + "/k";
            Info << removeField << endl;
            string runCommand = system(removeField);
        }
        
        if (epsilonFound)
        {
            string removeField = "rm " + masterDir + "/" + runTime.timeName() + "/epsilon";
            Info << removeField << endl;
            string runCommand = system(removeField);
        }
        
        if (omegaFound)
        {
            string removeField = "rm " + masterDir + "/" + runTime.timeName() + "/omega";
            Info << removeField << endl;
            string runCommand = system(removeField);
        }
    }
    
    volScalarField k
    (
        IOobject
        (
            "k",
         runTime.timeName(),
         mesh,
         IOobject::READ_IF_PRESENT,
         IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimensionSet(0, 2, -2, 0, 0, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );
    
    volScalarField epsilon
    (
        IOobject
        (
            "epsilon",
         runTime.timeName(),
         mesh,
         IOobject::READ_IF_PRESENT,
         IOobject::AUTO_WRITE
        ),
     mesh,
     dimensionedScalar("zero", dimensionSet(0, 2, -3, 0, 0, 0, 0), 0.0),
     zeroGradientFvPatchScalarField::typeName
    );
    
    volScalarField omega
    (
        IOobject
        (
            "omega",
         runTime.timeName(),
         mesh,
         IOobject::READ_IF_PRESENT,
         IOobject::AUTO_WRITE
        ),
     mesh,
     dimensionedScalar("zero", dimensionSet(0, 0, -2, 0, 0, 0, 0), 0.0),
     zeroGradientFvPatchScalarField::typeName
    );
    
    if (turbulenceFromStabilization && adaptTumbleFlow)
    {
        Info << "Using turbulence from tumble flow stabilization stage" << endl;
        
        if (!adaptedTumble)
        {
            FatalErrorIn("setEngineIVCflow/setTurbulence.H")
            << "Trying to initialize the turbulence from the tumble adaptation simulation, but it was not performed." << endl
            << exit(FatalError);
        }
        
        string tumbleAdaptationMode("pimpleFoam");
        fileName SimulationDir{args.rootPath() + "/" + args.caseName() + ".tumbleFlowAdaptation"};
        Info << "Simulation directory: " << SimulationDir << endl;
        
        // Create Simulation runTime:
        Foam::Time SimulationRunTime
        (
            Time::controlDictName,
            args.rootPath(),
            args.caseName() + ".tumbleFlowAdaptation"
        );
        
        // Loading Simulation controlDict:
        IOdictionary SimulationControlDict
        (
            IOobject
            (
                Time::controlDictName,
                SimulationRunTime.system(),
                SimulationRunTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );
        
        word latestTime{SimulationRunTime.findClosestTime(readScalar(SimulationControlDict.lookup("endTime"))).name()};
        
        //Check if fields exist:
        Info << "Checking if turbulence fields already exist in directory: " << SimulationDir << "/" << latestTime << endl;
        //k
        bool kSimFound{false};
        Info << "    k:    ";
        if (isFile(SimulationDir + "/" + latestTime + "/k"))
        {
            Info << "found" << endl;
            kSimFound = true;
        }
        else
        {
            Info << "NOT found" << endl;
        }
        
        //epsilon
        bool epsilonSimFound{false};
        Info << "    epsilon:    ";
        if (isFile(SimulationDir + "/" + latestTime + "/epsilon"))
        {
            Info << "found" << endl;
            epsilonSimFound = true;
        }
        else
        {
            Info << "NOT found" << endl;
        }
        
        //omega
        bool omegaSimFound{false};
        Info << "    omega:    ";
        if (isFile(SimulationDir + "/" + latestTime + "/omega"))
        {
            Info << "found" << endl;
            omegaSimFound = true;
        }
        else
        {
            Info << "NOT found" << endl;
        }
        
        //Create Simulation mesh:
        Foam::fvMesh SimulationMesh
        (
            Foam::IOobject
            (
                Foam::fvMesh::defaultRegion,
                latestTime,
                SimulationRunTime,
                Foam::IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );
        
        // Create other fields:
        volScalarField kSimulation
        (
            IOobject
            (
                "k",
                latestTime,
                SimulationMesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            ),
            SimulationMesh
        );
        
        volScalarField epsilonSimulation
        (
            IOobject
            (
                "epsilon",
                latestTime,
                SimulationMesh,
                IOobject::READ_IF_PRESENT,
                IOobject::NO_WRITE,
                false
            ),
            SimulationMesh,
            dimensionedScalar("zero", dimensionSet(0, 2, -3, 0, 0, 0, 0), 0.0),
            zeroGradientFvPatchScalarField::typeName
        );
        
        volScalarField omegaSimulation
        (
            IOobject
            (
                "omega",
                SimulationRunTime.findClosestTime(readScalar(SimulationControlDict.lookup("endTime"))).name(),
                SimulationMesh,
                IOobject::READ_IF_PRESENT,
                IOobject::NO_WRITE,
                false
            ),
            SimulationMesh,
            dimensionedScalar("zero", dimensionSet(0, 0, -2, 0, 0, 0, 0), 0.0),
            zeroGradientFvPatchScalarField::typeName
        );
        
        // Impose:
        forAll(k, celli)
        {
            k[celli] = kSimulation[celli];
            epsilon[celli] = epsilonSimulation[celli];
            omega[celli] = omegaSimulation[celli];
        }
        
        //In case either epsilon or omega where not computed, evaluate through their analitical correlation:
        if (!epsilonSimFound)
        {
            forAll(k, celli)
            {
                epsilon[celli] = omega[celli]*(0.09*k[celli]);
            }
        }
        else if (!omegaSimFound)
        {
            forAll(k, celli)
            {
                omega[celli] = epsilon[celli]/(0.09*(k[celli] + SMALL));
            }
        }
        else
        {
            FatalErrorIn("setEngineIVCflow/setTurbulence.H")
            << "Trying to initialize the turbulence from the tumble adaptation simulation, but both epsilon and omega fields were not found." << endl
            << exit(FatalError);
        }
    }
    else
    {
        // Global parameters:
        scalar Cmu75 = ::pow(0.09, .75);
        
        scalar up = 0.0;
        if (upFromMeanFlowSpeed)
        {
            // Computing mean flow speed
            {
                scalar Umean(0.0);
                scalar Vtot(0.0);
                
                forAll(U, celli)
                {
                    vector cCelli = mesh.C()[celli];
                    vector c = cCelli - tumbleCenter;
                    scalar rCelli = ::pow(sqr(c & xTtum) + sqr(c & yTtum), 0.5);
                    scalar dimCelli = ::pow(mesh.V()[celli], 1.0/3.0);
                    if (!((rCelli >= pistonRadius) && (cCelli.z() <= creviceMaxZ)))
                    {
                        Umean += ::mag(U[celli]) * mesh.V()[celli];
                        Vtot += mesh.V()[celli];
                    }
                }
                
                Umean /= Vtot;
                Info<< "Umean = " << Umean << endl;
                
                up = Cup * Umean;
            }
        }
        else
        {
            scalar uMeanP = 2.0 * stroke.value() * rpm.value() / 60.0;
            up = Cup * uMeanP;
        }
        
        scalar kMean = 1.5 * ::sqr(up);
        scalar epsMean = Cmu75 * ::pow(kMean, 1.5)/(CL * bore.value());
        scalar omegaMean = epsMean/(0.09 * (kMean + SMALL));
        
        Info << "Turbulence parameters:" << nl
        << "    up = " << up << " [m/s]" << nl
        << "    Li = " << (CL * bore.value()) << " [m]" << nl
        << "    k = " << kMean << " [m^2/s^2]" << nl
        << "    epsilon = " << epsMean << " [m^2/s^3]" << nl
        << "    omega = " << omegaMean << " [s^-2]" << endl;
        
        forAll(k, celli)
        {
            k[celli] = kMean;
            epsilon[celli] = epsMean;
            omega[celli] = epsMean/(0.09*(kMean + SMALL));
        }
    }
    
    k.write();
    epsilon.write();
    omega.write();
    
    k.correctBoundaryConditions();
    epsilon.correctBoundaryConditions();
    omega.correctBoundaryConditions();
    
    //Compute mean values:
    scalar kMean{0};
    scalar epsMean{0};
    scalar omegaMean{0};
    scalar volume{0};
    forAll(mesh.C(), celli)
    {
        kMean       += k[celli]*mesh.V()[celli];
        epsMean     += epsilon[celli]*mesh.V()[celli];
        omegaMean   += omega[celli]*mesh.V()[celli];
        volume      += mesh.V()[celli];
    }
    kMean       /=volume;
    epsMean     /=volume;
    omegaMean   /=volume;
    
    //Boundary conditions
    Info << "Setting boundary conditions for turbulence fields." << endl;
    
    IOdictionary changeDict
    (
        IOobject
        (
            "changeDictionaryDict.turbulenceBoundaryConditions",
            runTime.system(),
            runTime,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        )
    );
    
    dictionary kDict{};
    dictionary epsilonDict{};
    dictionary omegaDict{};
    
    dictionary BoundCondDict{};
    if (turbulenceDict.found("boundaryConditions"))
    {
        BoundCondDict = turbulenceDict.subDict("boundaryConditions");
        Info << "User-specified boundary conditions for turbulence fields: " << BoundCondDict << endl;
    }
    
    forAll(mesh.boundary(), patchi)
    {
        word patchName = mesh.boundary()[patchi].name();
        
        if (isA<wallFvPatch>(mesh.boundary()[patchi]))
        {
            dictionary dictPatchi{};
            
            //k
            if (BoundCondDict.found("k"))
            {
                dictionary BC{BoundCondDict.subDict("k")};
                BC.remove("value");
                dictPatchi.merge(BC);
            }
            else if (!kFound)
            {
                dictPatchi.set("type", "kqRWallFunction");
            }
            dictPatchi.set("value",("uniform " + std::to_string(kMean)).data());
            kDict.set(patchName, dictPatchi);
            dictPatchi = dictionary{};
            
            //epsilon
            if (BoundCondDict.found("epsilon"))
            {
                dictionary BC{BoundCondDict.subDict("epsilon")};
                BC.remove("value");
                dictPatchi.merge(BC);
            }
            else if (!epsilonFound)
            {
                dictPatchi.set("type", "epsilonWallFunction");
            }
            dictPatchi.set("value",("uniform " + std::to_string(epsMean)).data());
            epsilonDict.set(patchName, dictPatchi);
            dictPatchi = dictionary{};
            
            //omega
            if (BoundCondDict.found("omega"))
            {
                dictionary BC{BoundCondDict.subDict("omega")};
                BC.remove("value");
                dictPatchi.merge(BC);
            }
            else if (!omegaFound)
            {
                dictPatchi.set("type", "omegaWallFunction");
            }
            dictPatchi.set("value",("uniform " + std::to_string(omegaMean)).data());
            omegaDict.set(patchName, dictPatchi);
            dictPatchi = dictionary{};
        }
    }
    
    dictionary auxDict{};
    
    auxDict.set("boundaryField",kDict);
    changeDict.set("k", auxDict);
    
    auxDict.set("boundaryField",epsilonDict);
    changeDict.set("epsilon", auxDict);
    
    auxDict.set("boundaryField",omegaDict);
    changeDict.set("omega", auxDict);
    
    changeDict.regIOobject::write();
    
    string changeDictionary = 
    "changeDictionary -case " + args.rootPath() + "/" + args.caseName() +
    " -dict system/changeDictionaryDict.turbulenceBoundaryConditions";
    Info << changeDictionary << endl;
    label runCommand = system(changeDictionary);
}
