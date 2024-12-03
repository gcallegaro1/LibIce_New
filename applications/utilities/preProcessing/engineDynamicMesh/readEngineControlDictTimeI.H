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

//- Defined available mesh diffusivity approaches
wordList diffusionNames(2);
diffusionNames[0] = "uniform";
diffusionNames[1] = "inversePD";

//- List of user-defined diffusion types to test
List<word> readUserMeshDiffList(engineControlDict.lookup< List<word> >("meshDiffApproaches"));

if
(
    (currDynamicMesh == FvMOTION)
    &&
    testMeshMotion
)
{
    Info<< tab << "---> Reading user-defined methodologies for testing mesh diffusion" << endl;
    
    label totalUserDefDiff = readUserMeshDiffList.size();

    if(totalUserDefDiff > 0)
    {
        forAll(readUserMeshDiffList, di)
        {
            word userDefDiffI = readUserMeshDiffList[di];
            bool wrongName = true;
            
            forAll(diffusionNames, nameI)
            {
                word diffNameI = diffusionNames[nameI];
                if(userDefDiffI == diffNameI)
                {
                    wrongName = false;
                    break;
                }
            }
            
            if(wrongName)
            {
                FatalErrorIn("engineDynamicMesh/readEngineControlDictTimeI.H") << endl
                << "User-specified diffusion name '" << userDefDiffI << "' is not handled by the routine!" << endl
                << "Please specify one among the followings: " << diffusionNames << endl
                << exit(FatalError);
            }
        }
    }
    else
    {
        FatalErrorIn("engineDynamicMesh/readEngineControlDictTimeI.H") << endl
                << "Not specified any mesh diffusivity approach!" << endl
                << "Please specify one among the followings: " << diffusionNames << endl
                << exit(FatalError);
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

