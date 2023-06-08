Info << endl << "Adapting tumble flow field at chamber geometry at IVC." << endl;
if (adaptTumbleFlow)
{
    label runCommand{0};
    
    string SimulationDir = args.caseName() + ".tumbleFlowAdaptation";
    string logFileName = "setEngineIVCflow." + SimulationDir;
    string tumbleAdaptationMode("pimpleFoam");
    
    Info << "Simulation mode for tumble adaptation is:    " 
    << tumbleAdaptationMode 
    << endl;
    
    Info << "Directory for computation is:" << endl << "    " << args.rootPath() << "/" << SimulationDir << endl;
    
    if (dirExist(args.rootPath() + "/" + SimulationDir))
    {
        Info << "Simulation folder for " << tumbleAdaptationMode << " already exists. Overwriting." << endl;
        string codeToRun = "rm -r " + args.rootPath() + "/" + SimulationDir;
        Info << codeToRun << endl;
        runCommand = system(codeToRun);
    }
    
    // Create Simulation case folder from template:
    string TamplateDirName = " $POLIMI_UTIL/preProcessing/setEngineIVCflow/" + tumbleAdaptationMode + "Template/";
    string createSimulationDir =    "cp -r" + TamplateDirName + " " + 
                                              args.rootPath() + "/" + SimulationDir;
    Info << createSimulationDir << endl;
    runCommand = system(createSimulationDir);
    
    // Create Simulation runTime:
    Foam::Time SimulationRunTime
    (
        Time::controlDictName,
        args.rootPath(),
        SimulationDir
    );
    
    // Create Simulation mesh:
    string copyMesh =   "cp -r " +
                        args.rootPath() + "/" + args.caseName() + "/" + runTime.timeName() + "/polyMesh " + 
                        args.rootPath() + "/" + SimulationDir + "/" + SimulationRunTime.timeName() + "/";
    
    Info << copyMesh << endl;
    runCommand = system(copyMesh);
    
    Foam::fvMesh SimulationMesh
    (
        Foam::IOobject
        (
            Foam::fvMesh::defaultRegion,
            SimulationRunTime.timeName(),
            SimulationRunTime,
            Foam::IOobject::MUST_READ
        )
    );
    
// Create velocity field:
    string copyU =   "cp " +
                        args.rootPath() + "/" + args.caseName() + "/" + runTime.timeName() + "/U " + 
                        args.rootPath() + "/" + SimulationDir + "/" + SimulationRunTime.timeName() + "/";
    
    Info << copyU << endl;
    runCommand = system(copyU);
    
    volVectorField USimulation
    (
        IOobject
        (
            "U",
            SimulationRunTime.timeName(),
            SimulationMesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        SimulationMesh
    );
    
    forAll(USimulation, celli)
    {
        USimulation[celli] = Utum[celli];
    }
    
    scalar up = 0.0;
    if (upFromMeanFlowSpeed)
    {
        // Computing mean flow speed
        {
            scalar Umean(0.0);
            scalar Vtot(0.0);
            
            forAll(USimulation, celli)
            {
                vector cCelli = SimulationMesh.C()[celli];
                vector c = cCelli - tumbleCenter;
                scalar rCelli = ::pow(sqr(c & xTtum) + sqr(c & yTtum), 0.5);
                scalar dimCelli = ::pow(mesh.V()[celli], 1.0/3.0);
                if (!((rCelli >= pistonRadius) && (cCelli.z() <= creviceMaxZ)))
                {
                    Umean += ::mag(USimulation[celli]) * mesh.V()[celli];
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
    
    scalar Cmu75 = ::pow(0.09, .75);
    scalar kMean = 1.5 * ::sqr(up);
    scalar epsMean = Cmu75 * ::pow(kMean, 1.5)/(CL * bore.value());
    scalar omegaMean = epsMean/(0.09 * (kMean + SMALL));
    
    Info << "Turbulence parameters:" << nl
    << "    up = " << up << " [m/s]" << nl
    << "    Li = " << (CL * bore.value()) << " [m]" << nl
    << "    k = " << kMean << " [m^2/s^2]" << nl
    << "    epsilon = " << epsMean << " [m^2/s^3]" << nl
    << "    omega = " << omegaMean << " [s^-2]" << endl;
    
    // Create turbulence properties:
    volScalarField kSimulation
    (
        IOobject
        (
            "k",
            SimulationRunTime.timeName(),
            SimulationMesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
     SimulationMesh,
     dimensionedScalar("zero", dimensionSet(0, 2, -2, 0, 0, 0, 0), kMean),
     zeroGradientFvPatchScalarField::typeName
    );
    
    volScalarField nutSimulation
    (
        IOobject
        (
            "nut",
         SimulationRunTime.timeName(),
         SimulationMesh,
         IOobject::NO_READ,
         IOobject::AUTO_WRITE
        ),
     SimulationMesh,
     dimensionedScalar("zero", dimensionSet(0, 2, -1, 0, 0, 0, 0), 0.0),
     zeroGradientFvPatchScalarField::typeName
    );
    
    volScalarField epsilonSimulation
    (
        IOobject
        (
            "epsilon",
            SimulationRunTime.timeName(),
            SimulationMesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
     SimulationMesh,
     dimensionedScalar("zero", dimensionSet(0, 2, -3, 0, 0, 0, 0), epsMean),
     zeroGradientFvPatchScalarField::typeName
    );
    
    volScalarField omegaSimulation
    (
        IOobject
        (
            "omega",
         SimulationRunTime.timeName(),
         SimulationMesh,
         IOobject::NO_READ,
         IOobject::AUTO_WRITE
        ),
     SimulationMesh,
     dimensionedScalar("zero", dimensionSet(0, 0, -2, 0, 0, 0, 0), omegaMean),
     zeroGradientFvPatchScalarField::typeName
    );
    
    volScalarField pSimulation
    (
        IOobject
        (
            "p",
         SimulationRunTime.timeName(),
         SimulationMesh,
         IOobject::NO_READ,
         IOobject::AUTO_WRITE
        ),
     SimulationMesh,
     dimensionedScalar("zero", dimensionSet(0, 2, -2, 0, 0, 0, 0), 0.0),
     zeroGradientFvPatchScalarField::typeName
    );
    
    //Write fields
    Info << "Writing initial fields for Simulation." << endl;
    kSimulation.write();
    epsilonSimulation.write();
    omegaSimulation.write();
    nutSimulation.write();
    pSimulation.write();
    USimulation.write();
    
    // Setting Simulation control dictionaries:
    Info << "Setting simulation dictionaries." << endl;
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
    
    IOdictionary SimulationFvSolutions
    (
        IOobject
        (
            "fvSolution",
            SimulationRunTime.system(),
            SimulationRunTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );
    
    IOdictionary SimulationFvSchemes
    (
        IOobject
        (
            "fvSchemes",
            SimulationRunTime.system(),
            SimulationRunTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );
    
    
    
    IOdictionary SimulationMomentumTransport
    (
        IOobject
        (
            "momentumTransport",
            SimulationRunTime.constant(),
            SimulationRunTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );
    
    scalar Ctau = 1.0/40.0;
    scalar nTimes = 5;
    
    scalar TauTumb = ::mag((bore.value() / Uref));
    
    scalar minCellDim = 1e5;
    forAll(mesh.C(),celli)
    {
        minCellDim = min(minCellDim, ::pow(mesh.V()[celli], 1.0/3.0));
    }
    
    scalar dTforTumb = ::mag(minCellDim/Uref);
    
    SimulationControlDict.set("endTime", Ctau*TauTumb);
    SimulationControlDict.set("deltaT", dTforTumb);
    SimulationControlDict.set("writeInterval", (Ctau/nTimes)*TauTumb);
    
    Info << "Simulation parameters:" << nl
    << "endTime:    " << SimulationControlDict.lookup<scalar>("endTime") << nl
    << "deltaT:    " << SimulationControlDict.lookup<scalar>("deltaT") << nl
    << "writeInterval:    " << SimulationControlDict.lookup<scalar>("writeInterval") << nl
    << "maxCo:    " << SimulationControlDict.lookup<scalar>("maxCo") << nl
    << "adjustTimeStep:    " << SimulationControlDict.lookup<Switch>("adjustTimeStep") << nl;
    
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
    
    dictionary tumbleDict = engineGeometry.subDict("tumbleDict");
    
    if (tumbleDict.found("controlDict"))
    {
        dictionary dict = tumbleDict.subDict("controlDict");
        
        Info << "User-specified parameters in simulation controlDict: " << dict << endl;
        SimulationControlDict.merge(dict);
    }
    
    if (tumbleDict.found("fvSolution"))
    {
        dictionary dict = tumbleDict.subDict("fvSolution");
        
        Info << "User-specified parameters in simulation fvSolution: " << dict << endl;
        SimulationFvSolutions.merge(dict);
    }
    
    if (tumbleDict.found("fvSchemes"))
    {
        dictionary dict = tumbleDict.subDict("fvSchemes");
        
        Info << "User-specified parameters in simulation fvSchemes: " << dict << endl;
        SimulationFvSchemes.merge(dict);
    }
    
    if (tumbleDict.found("momentumTransport"))
    {
        dictionary dict = tumbleDict.subDict("momentumTransport");
        
        Info << "User-specified parameters in simulation momentumTransport: " << dict << endl;
        SimulationMomentumTransport.merge(dict);
    }
    
    //Write dictionaries:
    SimulationControlDict.regIOobject::write();
    SimulationFvSolutions.regIOobject::write();
    SimulationFvSchemes.regIOobject::write();
    SimulationMomentumTransport.regIOobject::write();
    
    //Setting boundary conditions:
    Info << "Setting boundary conditions for simulation." << endl;
    
    IOdictionary changeDict
    (
        IOobject
        (
            "changeDictionaryDict",
            SimulationRunTime.system(),
            SimulationRunTime,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        )
    );
    
    dictionary UDict{};
    dictionary kDict{};
    dictionary epsilonDict{};
    dictionary omegaDict{};
    dictionary nutDict{};
    
    dictionary BoundCondDict{};
    if (tumbleDict.found("boundaryConditions"))
    {
        BoundCondDict = tumbleDict.subDict("boundaryConditions");
        Info << "User-specified boundary conditions: " << BoundCondDict << endl;
    }
    
    forAll(SimulationMesh.boundary(), patchi)
    {
        word patchName = SimulationMesh.boundary()[patchi].name();
        
        if (isA<wallFvPatch>(SimulationMesh.boundary()[patchi]))
        {
            dictionary dictPatchi{};
            
            //velocity
            dictPatchi.set("type", "fixedValue");
            dictPatchi.set("value", "uniform (0 0 0)");
            UDict.set(patchName, dictPatchi);
            dictPatchi = dictionary{};
            
            //k
            if (BoundCondDict.found("k"))
            {
                dictionary BC{BoundCondDict.subDict("k")};
                BC.remove("value");
                dictPatchi.merge(BC);
            }
            else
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
            else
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
            else
            {
                dictPatchi.set("type", "omegaWallFunction");
            }
            dictPatchi.set("value",("uniform " + std::to_string(omegaMean)).data());
            omegaDict.set(patchName, dictPatchi);
            dictPatchi = dictionary{};
            
            //nut
            if (BoundCondDict.found("nut"))
            {
                dictionary BC{BoundCondDict.subDict("nut")};
                BC.remove("value");
                dictPatchi.merge(BC);
            }
            else
            {
                dictPatchi.set("type", "nutkWallFunction");
            }
            dictPatchi.set("value",("uniform " + std::to_string(0.0)).data());
            nutDict.set(patchName, dictPatchi);
            dictPatchi = dictionary{};
        }
    }
    
    dictionary auxDict{};
    
    auxDict.set("boundaryField",UDict);
    changeDict.set("U", auxDict);
    
    auxDict.set("boundaryField",kDict);
    changeDict.set("k", auxDict);
    
    auxDict.set("boundaryField",epsilonDict);
    changeDict.set("epsilon", auxDict);
    
    auxDict.set("boundaryField",omegaDict);
    changeDict.set("omega", auxDict);
    
    auxDict.set("boundaryField",nutDict);
    changeDict.set("nut", auxDict);
    
    changeDict.regIOobject::write();
    
    string changeDictionary = "changeDictionary -case " + args.rootPath() + "/" + SimulationDir + " > " + logFileName + ".changeDictionary.log";
    Info << changeDictionary << endl;
    runCommand = system(changeDictionary);
    
    if (parallelRunForTumbAdapt)
    {
        Info << "Simulation for tumble flow adaptation running in parallel on " 
        << procForTumbleAdaptation 
        << " processors. Preparing parallel run." 
        << endl;
        
        // Copy engineGeometry dictionary
        string copyEngineGeometry =   "cp " +
        args.rootPath() + "/" + args.caseName() + "/constant/engineGeometry " + 
        args.rootPath() + "/" + SimulationDir + "/constant/engineGeometry ";
        
        Info << copyEngineGeometry << endl;
        runCommand = system(copyEngineGeometry);
        
        if (originalDecomposeParDict)
        {
            // Copy decomposeParDict
            string copyDecomposeParDict =   "cp " +
            args.rootPath() + "/" + args.caseName() + "/system/decomposeParDict " + 
            args.rootPath() + "/" + SimulationDir + "/system/decomposeParDict ";
            
            Info << copyDecomposeParDict << endl;
            runCommand = system(copyDecomposeParDict);
        }
        
        // Set number of processors
        IOdictionary SimulationDecomposeParDict
        (
            IOobject
            (
                "decomposeParDict",
                SimulationRunTime.system(),
                SimulationRunTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                false
            )
        );
        
        {
            SimulationDecomposeParDict.remove("numberOfSubdomains");
            SimulationDecomposeParDict.add("numberOfSubdomains", procForTumbleAdaptation);
        }
        
        SimulationDecomposeParDict.regIOobject::write();
        
        if (originalDecomposeParDict)
        {
            // Decompose geometry
            string decomposeCylinderMesh = "decomposeCylinderMesh -case " + args.rootPath() + "/" + SimulationDir + " > " + logFileName + ".decomposeCylinderMesh.log";
            
            Info << decomposeCylinderMesh << endl;
            runCommand = system(decomposeCylinderMesh);
            
            string copyDecomposition =   "cp " +
            args.rootPath() + "/" + SimulationDir + "/constant/engineCylinderDecomposition " + 
            args.rootPath() + "/" + SimulationDir + "/" + SimulationRunTime.timeName() + "/engineCylinderDecomposition ";
            
            Info << copyDecomposition << endl;
            runCommand = system(copyDecomposition);
        }
        
        string decomposePar = "decomposePar -case " + args.rootPath() + "/" + SimulationDir + " > " + logFileName + ".decomposePar.log";
        
        Info << decomposePar << endl;
        runCommand = system(decomposePar);
    }

    // Running Simulation
    string runSimulation = tumbleAdaptationMode + " -case " + args.rootPath() + "/" + SimulationDir;
    
    if (parallelRunForTumbAdapt)
    {
        runSimulation = "mpirun -np " + Foam::name(procForTumbleAdaptation) + " " + runSimulation + " -parallel";
    }
    
    runSimulation = runSimulation + " > " + logFileName + ".RunSimulation.log";
    
    Info << runSimulation << endl;
    runCommand = system(runSimulation);
    
    // Reconstructing case
    if (parallelRunForTumbAdapt)
    {
        string reconstructCase = "reconstructPar -case " + args.rootPath() + "/" + SimulationDir + " > " + logFileName + ".reconstruct.log";
        
        Info << reconstructCase << endl;
        runCommand = system(reconstructCase);
        
        string removeDecomposedCase = "rm -r " + args.rootPath() + "/" + SimulationDir + "/processor*";
        
        Info << removeDecomposedCase << endl;
        runCommand = system(removeDecomposedCase);
    }
    
    // Coping back flow field to Utum
    volVectorField UtumFinal
    (
        IOobject
        (
            "U",
         SimulationRunTime.findClosestTime(readScalar(SimulationControlDict.lookup("endTime"))).name(),
         SimulationMesh,
         IOobject::MUST_READ,
         IOobject::AUTO_WRITE
        ),
     SimulationMesh
    );
    
    forAll(mesh.C(), celli)
    {
        Utum[celli] = UtumFinal[celli];
    }
    
    // Scaling flow-field to match tumble ratio
    scalar Umax = 0.0;
    forAll(mesh.C(), celli)
    {
        Umax = ::max(Umax, ::mag(Utum[celli]));
    }
    
    scalar newTumbRat = computeTumbRatio(mesh, xTtum, yTtum, tumbleCenter, zTtum, pistonRadius, creviceMaxZ, Utum, rpm.value(), computeTumbleOnPlane);
    scalar scalingFactor = tumbleRPMRatio.value() / newTumbRat;
    
    Info << "Current Tumble ratio: " << newTumbRat
    << endl
    << "Required Tumble ratio: " << tumbleRPMRatio
    << endl
    << "Rescaling factor: " << scalingFactor
    << endl;
    
    Info << "Maximum tumble speed before rescaling: " << Umax << " [m/s]" << endl;
    
    Umax = 0.0;
    forAll(mesh.C(), celli)
    {
        Utum[celli] *= scalingFactor;
        Umax = ::max(Umax, ::mag(Utum[celli]));
    }
    
    Info << "Maximum tumble speed after rescaling: " << Umax << " [m/s]" << endl;
    
    adaptedTumble = true;
}
else
{
    Info << "Skipping tumble flow adaptation." << endl;
}
