// * * Mesh generation * * //

//- Which dynamic mesh approach has to be used?
fileName dynMeshSubDictFileName(args.rootPath()+"/"+args.caseName()+"/constant/engineGeometry");
word dynMeshSubDict = "engineTopoChangerMeshType";

word userDefDynamicMeshApproach = engineCycles.readDynamicMeshApproachForMeshI
                                    (
                                        dynMeshSubDictFileName,
                                        dynMeshSubDict,
                                        iTime,
                                        "case",
                                        debug
                                    );


if(userDefDynamicMeshApproach == "fvMotionEngineMesh")
{
    currDynamicMesh = FvMOTION;
}
else if(userDefDynamicMeshApproach == "pistonLayer")
{
    currDynamicMesh = LAYERING;
}
else
{
    FatalErrorIn("engineDynamicMesh.C/readEngineControlDictTimeI.H") << endl
        << "Not available dynamicMesh approach!" << endl
        << "Please specify one of the following approaches inside 'constant/engineGeometry' dictionary:" << endl
        << "    'fvMotionEngineMesh' --> mesh deformation" << endl
        << "    'pistonLayer' --> layer addition/removal" << endl
        << exit(FatalError);
}



//- Is there a user-imposed next time for mesh generation (hence, end-time for current mesh duration)
//  for each mesh type?
fileName timeForMeshGenSubDictFileName(args.rootPath()+"/"+args.caseName()+"/system/engineControlDict");
word timeForMeshGenSubDict = "forceMeshGeneration";

//---> Dynamic mesh
//------> First detect if iTime is a previously user-imposed time for mesh generation (only for dynamic meshes)
bool userImposedCurTimeForDynamicMeshGen = false;

{
    scalar tol = 0.001;
    
    if
    (
        (iTime < (OLDUserEndTimeForDynamicMesh+tol))
        &&
        (iTime > (OLDUserEndTimeForDynamicMesh-tol))
    )
    {
        userImposedCurTimeForDynamicMeshGen = true;
    }
}

//------> Then, updated imposed user end-time and OLD user end-time (if different)
scalar userEndTimeForDynamicMesh = engineCycles.readUserImposedNextTimeForMeshGen
                                    (
                                        timeForMeshGenSubDictFileName,
                                        timeForMeshGenSubDict,
                                        iTime,
                                        "case",
                                        debug
                                    );
                                    
if(userEndTimeForDynamicMesh > 0)
{
    Info<< tab << "---> Read next user-imposed time for 'case' mesh generation = " << userEndTimeForDynamicMesh << " [CAD]" << endl;
    
    scalar tol = 0.001;
    
    if((userEndTimeForDynamicMesh-tol) > OLDUserEndTimeForDynamicMesh)
    {
        OLDUserEndTimeForDynamicMesh = userEndTimeForDynamicMesh;
    }
}


//---> Exhaust closed manifold
scalar userEndTimeForClosedExhaustMesh = engineCycles.readUserImposedNextTimeForMeshGen
                                    (
                                        timeForMeshGenSubDictFileName,
                                        timeForMeshGenSubDict,
                                        iTime,
                                        "closedExhaust",
                                        debug
                                    );
                                    
if(userEndTimeForClosedExhaustMesh > 0)
{
    Info<< tab << "---> Read next user-imposed time for 'closedExhaust' mesh generation = " << userEndTimeForClosedExhaustMesh << " [CAD]" << endl;
}


//---> Intake closed manifold                              
scalar userEndTimeForClosedIntakeMesh = engineCycles.readUserImposedNextTimeForMeshGen
                                    (
                                        timeForMeshGenSubDictFileName,
                                        timeForMeshGenSubDict,
                                        iTime,
                                        "closedIntake",
                                        debug
                                    );
                                    
if(userEndTimeForClosedIntakeMesh > 0)
{
    Info<< tab << "---> Read next user-imposed time for 'closedIntake' mesh generation = " << userEndTimeForClosedIntakeMesh << " [CAD]" << endl;
}





// * * Mesh diffusivity approaches * * //

//- User-defined "default" diffusion type
//  and list of additional user-defined diffusion types
//  to test, in case on non-satisfactory mesh duration.
word readUserMeshDiff = "none";
DynamicList<word> readUserAddMeshDiffNames(0);
DynamicList<scalar> readUserAddMeshDiffLimits(0);

if
(
    (currDynamicMesh == FvMOTION)
    &&
    testMeshMotion
)
{
    //- Define location of all dictonaries for mesh diffusion
    string dynamicMeshDictsPath = "constant/dynamicDict";


    //- Read the user-defined "default" diffusion type
    readUserMeshDiff = engineControlDict.lookup<word>("meshDiffApproach"); 
    
    Info<< tab << "---> Read the following methodology for testing mesh diffusion: '" << readUserMeshDiff << "'" << endl;
    
    //--- Handle not defined dictionaries for each engine phase
    DynamicList<word> missingMeshDiffDicts(0);
    
    for(label phaseI = INTAKE; phaseI <= COMPRESSION; phaseI++)
    {
        //- Define the dictionary name for the engine phaseI 
        enginePhase enginePhaseI = static_cast<enginePhase>(phaseI);
        word enginePhaseNameI = word(enginePhaseName[enginePhaseI]);
                
        string dynamicMeshDictNameI = "dynamicMeshDict_" + readUserMeshDiff + "_" + enginePhaseNameI;
        string dynamicMeshDictFileI = dynamicMeshDictsPath+"/"+dynamicMeshDictNameI;
        
        //- Check if the file dictionary exists
        bool dynamicMeshDictExists(false);         
        dynamicMeshDictExists = fileExist(dynamicMeshDictFileI, verbose);

        if(!dynamicMeshDictExists)
        {
            missingMeshDiffDicts.append(dynamicMeshDictNameI);
        }
    }
    
    if(missingMeshDiffDicts.size() > 0)
    {
        FatalErrorIn("engineDynamicMesh/readEngineControlDictTimeI.H") << endl
            << "For the user-specified 'meshDiffApproach' called '" 
            << readUserMeshDiff << "' the following dictionaries '"
            << missingMeshDiffDicts << "' are not available inside folder '"
            << dynamicMeshDictsPath << "'." << endl
            << "Please provide each missing dictionary!" << endl
            << exit(FatalError);
    }
    
    
    //- Read the additional user-defined diffusion types and when they need to be tested 
    List< Tuple2< word,scalar > > userDefMeshDiffs(engineControlDict.lookup< List< Tuple2< word,scalar > > >("additionalMeshDiffApproaches"));
    
    forAll(userDefMeshDiffs, valI)
    {
        word meshDiffNameI = userDefMeshDiffs[valI].first();        
        scalar limitI = userDefMeshDiffs[valI].second(); 
        
        limitI = engineCycles.roundScalar(limitI,1,debug);
        
        
        //--- Store dictionary names and mesh duration limits
        //    for each additional user-defined diffusion type
        readUserAddMeshDiffNames.append(meshDiffNameI);
        readUserAddMeshDiffLimits.append(limitI);
        
        
        
        //--- Handle not defined dictionaries for each engine phase
        DynamicList<word> missingMeshDiffDicts(0);
        
        for(label phaseI = INTAKE; phaseI <= COMPRESSION; phaseI++)
        {
            //- Define the dictionary name for the engine phaseI 
            enginePhase enginePhaseI = static_cast<enginePhase>(phaseI);
            word enginePhaseNameI = word(enginePhaseName[enginePhaseI]);
            
            string dynamicMeshDictNameI = "dynamicMeshDict_" + meshDiffNameI + "_" + enginePhaseNameI;
            string dynamicMeshDictFileI = dynamicMeshDictsPath+"/"+dynamicMeshDictNameI;
            
            //- Check if the file dictionary exists
            bool dynamicMeshDictExists(false);         
            dynamicMeshDictExists = fileExist(dynamicMeshDictFileI, verbose);

            if(!dynamicMeshDictExists)
            {
                missingMeshDiffDicts.append(dynamicMeshDictNameI);
            }
        }
        
        if(missingMeshDiffDicts.size() > 0)
        {
            FatalErrorIn("engineDynamicMesh/readEngineControlDictTimeI.H") << endl
                << "For the user-specified 'additionalMeshDiffApproaches' called '" 
                << meshDiffNameI << "' the following dictionaries '"
                << missingMeshDiffDicts << "' are not available inside folder '"
                << dynamicMeshDictsPath << "'." << endl
                << "Please provide each missing dictionary!" << endl
                << exit(FatalError);
        }
    }
    
    
    if(readUserAddMeshDiffNames.size() > 0)
    {
        Info<< tab << "---> Read the following additional methodologies for testing mesh diffusion:" << endl;
        
        forAll(readUserAddMeshDiffNames, diffI)
        {
            Info << tab << tab << " '" << readUserAddMeshDiffNames[diffI] 
                 << "', which will be tested if mesh duration is < "
                 << readUserAddMeshDiffLimits[diffI] << " [CAD]" << endl;
        }
    }
    else
    {
        Info<< tab << "---> No additional methodologies are read for testing mesh diffusion" << endl;
    }
}



// * * Are there additional cellSets that need to be mapped in dynamic meshes? * * //

DynamicList<word> additionalMeshSubRegions(0);

if(engineCycles.engineDict().found("userOutputCellSetsNamesTopMap"))
{
    List<word> readAddMeshSubRegList(engineCycles.engineDict().lookup< List<word> >("userOutputCellSetsNamesTopMap"));
    
    if(readAddMeshSubRegList.size() > 0)
    {
        forAll(readAddMeshSubRegList, wordI)
        {
            additionalMeshSubRegions.append(readAddMeshSubRegList[wordI]);
        }
        
        Info<< tab << "---> Read the following additional cellSets that need to be mapped in dynamic meshes: '";
        
        forAll(additionalMeshSubRegions, subRegI)
        {
            Info << additionalMeshSubRegions[subRegI];
            
            if(subRegI < (additionalMeshSubRegions.size()-1))
            {
                Info << " ";
            }
            else
            {
                Info<< "'" << endl;
            }
        }
    }
}

