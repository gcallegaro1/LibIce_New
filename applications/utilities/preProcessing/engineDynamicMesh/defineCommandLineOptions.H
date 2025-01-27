// **** Define command-line options and handle possible inconsistencies (in case of meshTest)

const bool debug  = args.optionFound("debug");
const bool writeOnlyCommands  = args.optionFound("writeOnlyCommands");
const bool meshTest  = args.optionFound("meshTest");
bool topoSetTest  = args.optionFound("topoSetTest");
bool changeDictCreatePatchTest  = args.optionFound("changeDictCreatePatchTest");
bool testMeshMotion  = args.optionFound("testMeshMotion");
bool createBafflesTest  = args.optionFound("createBafflesTest");
bool verbose  = args.optionFound("verbose");


//- Variables for "meshTest" with option "testMeshMotion"
scalar dtMovingMesh = 0.1;
scalar durationToTest = 10;
scalar writeIntMovingMesh = dtMovingMesh;

if(meshTest)
{
    Info<< "-------------------------------------------------------" << endl;
    Info<< tab << "The utility is running under MESH TEST MODE!" << endl;
    Info<< "-------------------------------------------------------" << endl;
    
    if(testMeshMotion)
    {
        if (args.optionReadIfPresent("deltaTheta", dtMovingMesh) && args.optionReadIfPresent("durationToTest", durationToTest) && topoSetTest)
        { 
            dtMovingMesh = roundScalar(dtMovingMesh,1,debug);
            durationToTest = roundScalar(durationToTest,1,debug);
        }
        else if (!topoSetTest)
        {
            FatalErrorIn(args.executable())
                << "topoSetTest not activated, please specify:" << nl << nl
                << "    -topoSetTest"<< nl << nl
                << exit(FatalError);
        }
        else if (!changeDictCreatePatchTest)
        {
            FatalErrorIn(args.executable())
                << "changeDictCreatePatchTest not activated, please specify:" << nl << nl
                << "    -changeDictCreatePatchTest"<< nl << nl
                << exit(FatalError);
        }
        else if (args.optionReadIfPresent("deltaTheta", dtMovingMesh))
        {
            dtMovingMesh = roundScalar(dtMovingMesh,1,debug);
            
            Info << "Using default value for durationToTest" << endl;
        }
        else if (args.optionReadIfPresent("durationToTest", durationToTest))
        {
            durationToTest = roundScalar(durationToTest,1,debug);
            
            Info << "Using default value for deltaTheta" << endl;
        }
        else
        {
            Info << "Using default value for both deltaTheta and durationToTest" << endl;
        }         	
    }

    //- Write interval MUST be equal to deltaTheta to guarantee the writing of a possible
    //  bad mesh deformation.
    writeIntMovingMesh = dtMovingMesh;
            
    Info << "deltaTheta = " << dtMovingMesh << endl;
    Info << "durationToTest = " << durationToTest << endl;
    Info << "writeIntervalMovingMesh = " << writeIntMovingMesh << endl;
}
else
{
    //- If not meshTest, set all variables as TRUE
    topoSetTest = true;
    testMeshMotion = true;
    createBafflesTest = true;
    changeDictCreatePatchTest = true;
}


