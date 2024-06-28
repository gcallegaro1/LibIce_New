Info << endl << "Adapting tumble flow field at chamber geometry at IVC." << endl << endl;
if (adaptationDict.lookup<Switch>("active"))
{
    // Creating tumble flow adaptation simulation directory
    string baseSimulationDir = args.caseName() + ".tumbleFlowAdaptation";
    string SimulationDir = args.rootPath() + "/" + baseSimulationDir;
    string logFileName = args[0] + "." + baseSimulationDir + ".log";
    string tumbleAdaptationMode("pimpleFoam");

    Info << "Directory for simulation: " << SimulationDir << endl;
    Info << "Simulation mode: " << tumbleAdaptationMode << endl;
    Info << "Log file: " << logFileName << endl << endl;

    if (dirExist(SimulationDir))
    {
        Info << "Simulation folder for " << tumbleAdaptationMode << " already exists. Overwriting." << endl;
        string codeToRun = "rm -r " + SimulationDir;
        runCommand(codeToRun);
    }
    string codeToRun = "rm -r " + logFileName;
    runCommand(codeToRun, false);
    
    // Create Simulation case folder from template:
    Info << "Creating simulation folder" << endl;
    string TamplateDirName = " $POLIMI_UTIL/preProcessing/" + args[0] + "/" + tumbleAdaptationMode + "Template/";
    string createSimulationDir =    "cp -r" + TamplateDirName + " " + SimulationDir;
    runCommand(createSimulationDir);
    
    // Create Simulation runTime:
    Info << "Create time" << endl;
    Foam::Time SimulationRunTime
    (
        Time::controlDictName,
        args.rootPath(),
        baseSimulationDir
    );
    
    // Create Simulation mesh:
    Info << "Create mesh" << endl;
    string copyMesh =   "cp -r " +
                        args.rootPath() + "/" + args.caseName() + "/" + runTime.timeName() + "/polyMesh " + 
                        SimulationDir + "/" + SimulationRunTime.timeName() + "/.";
    runCommand(copyMesh);
    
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
    Info << "Creating velocity field" << endl;
    string copyU =   "cp " +
                        args.rootPath() + "/" + args.caseName() + "/" + runTime.timeName() + "/U " + 
                        SimulationDir + "/" + SimulationRunTime.timeName() + "/.";
    runCommand(copyU);
    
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
        USimulation[celli] = U_tumble[celli];
    }
    
    // Setting turbulence
    scalar Cup = turbulenceDict.lookup<scalar>("Cup");
    scalar CL = turbulenceDict.lookup<scalar>("CL");

    scalar Umean{};
    scalar up{};
    if (turbulenceDict.lookup<Switch>("upFromMeanFlowSpeed"))
    {
        Info << "Setting turbulence with respect to mean flow speed" << endl;
        // Computing mean flow speed
        {
            scalar Vtot(0.0);
            
            forAll(USimulation, celli)
            {
                Umean += ::mag(USimulation[celli]) * SimulationMesh.V()[celli];
                Vtot += SimulationMesh.V()[celli];
            }
            
            Umean /= Vtot;
        }
    }
    else
    {
        Info << "Setting turbulence with respect to mean piston speed" << endl;
        Umean = 2.0 * stroke.value() * rpm.value() / 60.0;
    }
    up = Cup * Umean;

    scalar Cmu75 = ::pow(0.09, .75);
    scalar kMean = 1.5 * ::sqr(up);
    scalar epsMean = Cmu75 * ::pow(kMean, 1.5)/(CL * bore.value());
    scalar omegaMean = epsMean/(0.09 * (kMean + SMALL));
    
    Info << "Turbulence parameters:" << nl
    << "    Cup (u'/Umean): " << Cup << nl
    << "    CL (Li/bore): " << CL << nl
    << "    Umean: " << Umean << " [m/s]" << nl
    << "    u': " << up << " [m/s]" << nl
    << "    Li = " << (CL * bore.value()) << " [m]" << nl
    << "    k = " << kMean << " [m^2/s^2]" << nl
    << "    epsilon = " << epsMean << " [m^2/s^3]" << nl
    << "    omega = " << omegaMean << " [s^-2]" << endl << endl;
    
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
    Info << "Writing initial fields for simulation." << endl;
    kSimulation.write();
    epsilonSimulation.write();
    omegaSimulation.write();
    nutSimulation.write();
    pSimulation.write();
    USimulation.write();
    
    // Setting Simulation control dictionaries:
    Info << "Setting simulation dictionaries" << endl;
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
    
    scalar TauTumb = ::mag((bore.value() / Umean));
    
    scalar minCellDim = 1e5;
    forAll(mesh.C(),celli)
    {
        minCellDim = min(minCellDim, ::pow(mesh.V()[celli], 1.0/3.0));
    }
    
    scalar dTforTumb = ::mag(minCellDim/Umean);
    
    SimulationControlDict.set("endTime", Ctau*TauTumb);
    SimulationControlDict.set("deltaT", dTforTumb);
    SimulationControlDict.set("writeInterval", (Ctau/nTimes)*TauTumb);
    
    Info << "Automatic simulation parameters:" << nl
    << "endTime:    " << SimulationControlDict.lookup<scalar>("endTime") << nl
    << "deltaT:    " << SimulationControlDict.lookup<scalar>("deltaT") << nl
    << "writeInterval:    " << SimulationControlDict.lookup<scalar>("writeInterval") << nl
    << "maxCo:    " << SimulationControlDict.lookup<scalar>("maxCo") << nl
    << "adjustTimeStep:    " << SimulationControlDict.lookup<Switch>("adjustTimeStep") << nl << nl;
    
    // Overwrite user-specified parameters
    if (adaptationDict.found("controlDict"))
    {
        dictionary dict = adaptationDict.subDict("controlDict");
        Info << "User-specified parameters in simulation controlDict: " << dict << endl << endl;
        SimulationControlDict.merge(dict);
    }
    
    if (adaptationDict.found("fvSolution"))
    {
        dictionary dict = adaptationDict.subDict("fvSolution");
        Info << "User-specified parameters in simulation fvSolution: " << dict << endl << endl;
        SimulationFvSolutions.merge(dict);
    }
    
    if (adaptationDict.found("fvSchemes"))
    {
        dictionary dict = adaptationDict.subDict("fvSchemes");
        Info << "User-specified parameters in simulation fvSchemes: " << dict << endl << endl;
        SimulationFvSchemes.merge(dict);
    }
    
    if (adaptationDict.found("momentumTransport"))
    {
        dictionary dict = adaptationDict.subDict("momentumTransport");
        Info << "User-specified parameters in simulation momentumTransport: " << dict << endl << endl;
        SimulationMomentumTransport.merge(dict);
    }
    
    //Write dictionaries:
    SimulationControlDict.regIOobject::write();
    SimulationFvSolutions.regIOobject::write();
    SimulationFvSchemes.regIOobject::write();
    SimulationMomentumTransport.regIOobject::write();
    
    // //Setting boundary conditions:
    // Info << "Setting boundary conditions for simulation." << endl;
    
    // IOdictionary changeDict
    // (
    //     IOobject
    //     (
    //         "changeDictionaryDict",
    //         SimulationRunTime.system(),
    //         SimulationRunTime,
    //         IOobject::NO_READ,
    //         IOobject::NO_WRITE,
    //         false
    //     )
    // );
    
    // dictionary UDict{};
    // dictionary kDict{};
    // dictionary epsilonDict{};
    // dictionary omegaDict{};
    // dictionary nutDict{};
    
    // dictionary BoundCondDict{};
    // if (tumbleDict.found("boundaryConditions"))
    // {
    //     BoundCondDict = tumbleDict.subDict("boundaryConditions");
    //     Info << "User-specified boundary conditions: " << BoundCondDict << endl;
    // }
    
    // forAll(SimulationMesh.boundary(), patchi)
    // {
    //     word patchName = SimulationMesh.boundary()[patchi].name();
        
    //     if (isA<wallFvPatch>(SimulationMesh.boundary()[patchi]))
    //     {
    //         dictionary dictPatchi{};
            
    //         //velocity
    //         dictPatchi.set("type", "fixedValue");
    //         dictPatchi.set("value", "uniform (0 0 0)");
    //         UDict.set(patchName, dictPatchi);
    //         dictPatchi = dictionary{};
            
    //         //k
    //         if (BoundCondDict.found("k"))
    //         {
    //             dictionary BC{BoundCondDict.subDict("k")};
    //             BC.remove("value");
    //             dictPatchi.merge(BC);
    //         }
    //         else
    //         {
    //             dictPatchi.set("type", "kqRWallFunction");
    //         }
    //         dictPatchi.set("value",("uniform " + std::to_string(kMean)).data());
    //         kDict.set(patchName, dictPatchi);
    //         dictPatchi = dictionary{};
            
    //         //epsilon
    //         if (BoundCondDict.found("epsilon"))
    //         {
    //             dictionary BC{BoundCondDict.subDict("epsilon")};
    //             BC.remove("value");
    //             dictPatchi.merge(BC);
    //         }
    //         else
    //         {
    //             dictPatchi.set("type", "epsilonWallFunction");
    //         }
    //         dictPatchi.set("value",("uniform " + std::to_string(epsMean)).data());
    //         epsilonDict.set(patchName, dictPatchi);
    //         dictPatchi = dictionary{};
            
    //         //omega
    //         if (BoundCondDict.found("omega"))
    //         {
    //             dictionary BC{BoundCondDict.subDict("omega")};
    //             BC.remove("value");
    //             dictPatchi.merge(BC);
    //         }
    //         else
    //         {
    //             dictPatchi.set("type", "omegaWallFunction");
    //         }
    //         dictPatchi.set("value",("uniform " + std::to_string(omegaMean)).data());
    //         omegaDict.set(patchName, dictPatchi);
    //         dictPatchi = dictionary{};
            
    //         //nut
    //         if (BoundCondDict.found("nut"))
    //         {
    //             dictionary BC{BoundCondDict.subDict("nut")};
    //             BC.remove("value");
    //             dictPatchi.merge(BC);
    //         }
    //         else
    //         {
    //             dictPatchi.set("type", "nutkWallFunction");
    //         }
    //         dictPatchi.set("value",("uniform " + std::to_string(0.0)).data());
    //         nutDict.set(patchName, dictPatchi);
    //         dictPatchi = dictionary{};
    //     }
    // }
    
    // dictionary auxDict{};
    
    // auxDict.set("boundaryField",UDict);
    // changeDict.set("U", auxDict);
    
    // auxDict.set("boundaryField",kDict);
    // changeDict.set("k", auxDict);
    
    // auxDict.set("boundaryField",epsilonDict);
    // changeDict.set("epsilon", auxDict);
    
    // auxDict.set("boundaryField",omegaDict);
    // changeDict.set("omega", auxDict);
    
    // auxDict.set("boundaryField",nutDict);
    // changeDict.set("nut", auxDict);
    
    // changeDict.regIOobject::write();
    
    // string changeDictionary = "changeDictionary -case " + args.rootPath() + "/" + SimulationDir + " > " + logFileName + ".changeDictionary.log";
    // Info << changeDictionary << endl;
    // runCommand = system(changeDictionary);
    
    // Check if running in parallel
    label numProcs = adaptationDict.lookup<label>("numProcs");
    Switch parallelRun = (numProcs > 1);
    if (parallelRun)
    {
        Info << "Simulation running in parallel on " << numProcs << " processors. "
        << "Preparing parallel run." << endl;
        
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
        SimulationDecomposeParDict.remove("numberOfSubdomains");
        SimulationDecomposeParDict.add("numberOfSubdomains", numProcs);
        SimulationDecomposeParDict.regIOobject::write();
        
        string decomposePar = "decomposePar -case " + SimulationDir + " >> " + logFileName;
        runCommand(decomposePar);
    }

    // Running Simulation
    Info << "Running simulation" << endl;
    string runSimulation = tumbleAdaptationMode + " -case " + SimulationDir;
    
    if (parallelRun)
    {
        runSimulation = "mpirun -np " + Foam::name(numProcs) + " " + runSimulation + " -parallel";
    }
    
    runSimulation = runSimulation + " >> " + logFileName;
    runCommand(runSimulation);
    
    // Reconstructing case
    if (parallelRun)
    {
        Info << "Reconstructing" << endl;
        string reconstructCase = "reconstructPar -case " + SimulationDir + " >> " + logFileName;
        runCommand(reconstructCase);
        
        string removeDecomposedCase = "rm -r " + SimulationDir + "/processor*";
        runCommand(removeDecomposedCase);
    }
    
    // Coping back flow field to Utum
    Info << "Retrieving adapted flow field" << endl;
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
    forAll(USimulation, celli)
    {
        U_tumble[celli] = UtumFinal[celli];
    }
    
    // Scaling flow-field to match tumble ratio
    Info << "Rescaling adapted flow field to match target tumble ratio" << endl;
    scalar newTumbRat = computeTumbRatio(mesh, XY, xyTumb, xySwirl, tumbleCenter, swirlCenter, cylinderRadius, chamberRange[0], U_tumble, rpm.value(), tumbleTol);
    scalar scalingFactor = tumbleRPMRatio.value() / newTumbRat;
    
    Info << "Current Tumble ratio: " << newTumbRat << endl
    << "Required Tumble ratio: " << tumbleRPMRatio << endl
    << "Rescaling factor: " << scalingFactor << endl << endl;
    
    scalar Umax = 0.0;
    forAll(mesh.C(), celli)
    {
        Umax = ::max(Umax, ::mag(U_tumble[celli]));
    }
    Info << "Maximum tumble speed before rescaling: " << Umax << " [m/s]" << endl;
    
    Umax = 0.0;
    forAll(mesh.C(), celli)
    {
        U_tumble[celli] *= scalingFactor;
        Umax = ::max(Umax, ::mag(U_tumble[celli]));
    }
    Info << "Maximum tumble speed after rescaling: " << Umax << " [m/s]" << endl;

    // Purge if needed
    if (adaptationDict.lookupOrDefault("purge",Switch(false)))
    {
        Info << "Purging simulation for tumble flow adaptation" << endl;
        string command = "rm -r " + SimulationDir + " " + logFileName;
        runCommand(command);
    }
}
else
{
    Info << "Skipping tumble flow adaptation." << endl  << endl;
}
