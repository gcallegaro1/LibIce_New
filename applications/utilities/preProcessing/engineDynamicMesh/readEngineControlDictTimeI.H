// * * Mesh generation * * //

//- Which dynamic mesh approach has to be used?
word userDefDynamicMeshApproach(engineCycles.engineDict().lookup("engineTopoChangerMesh")); //MODIFICARE!!<---- Da leggere nell'engineGoemetry trovato per questo istante (o fase!)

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

//-------> DEFINE "userDefDynamicMeshApproach" similarly to what is done in setFullCycleCase!!! <<----- WARNING!!
//         READ engineGeometry "engineTopoChangerMesh", created as below, and modify the local value inside "engineGeometry".
//   Example:
/*
    additionalCaseSetupNames
    (
        (init_openInjector      (385.3 468))
        (init_exhaust           (124.4 266))
        (setFields_124.4_cycle0 (124.4 124.4))
        //(setFields_124.4_cycleN (124.4 124.4))
    );
*/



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


