 // **** Test the mesh motion for the "fvMotionEngineMesh" approach
 
Info<< "--------------------------------" << endl;
if(meshTest)
{
    Info<< tab << "Test mesh deformation with '" << dynamicMeshApproachName[currDynamicMesh] << "' approach on final mesh to check maximum mesh validity for: " 
         << durationToTest << " [CAD], start is : " << iTime << " [CAD], end is : " << iTime+durationToTest << " [CAD]"  << nl << endl;
}
else
{
    Info<< tab << "Test mesh deformation with '" << dynamicMeshApproachName[currDynamicMesh] << "' approach to check maximum mesh validity: " 
         << "start time is : " << iTime << " [CAD]"  << nl << endl;
}



//- Define moveOutput.txt file for detecting maximum mesh validity (Only in case of MESH TEST, otherwise is already created)
if(meshTest)
{
    Info << "---> Creating moveOutput.txt file for detecting maximum mesh validity" << endl;

    std::fstream moveFile;
    moveFile.open ("moveOutput.txt",std::fstream::out | std::fstream::trunc);
    moveFile << iTime <<" " << "\n" ;
    moveFile.close();
}



//- Search latest-time mesh directory (Only in case of MESH TEST)
scalar angleFound = -GREAT;

if(meshTest)
{
    #include "createTime.H"

    Info << "---> Searching for latest time mesh directory" << endl;

    scalar startAngle = runTime.deltaTValue();  //deltaTValue on controlDict is the 1st printed mesh time
    scalar deltaAngle = runTime.deltaTValue();
    bool foundAngle = false;
    scalar curAngle = startAngle;

    label nIter = 0;

    do
    {
        word dirToCheck = caseName;
        dirToCheck += "/";
        //Info << "dirToCheck pre = " << dirToCheck << endl;
        dirToCheck += Foam::name(curAngle);
        //Info << "dirToCheck post = " << dirToCheck << endl;
            
        if
        (
            dirExist(dirToCheck)
        )
        {
            foundAngle = true;
            angleFound = curAngle;
            curAngle = curAngle+deltaAngle;
            nIter++;
        }
        else
        {
            break;
        }
        
    }while(nIter < 100000);

    if(!foundAngle)
    {
        FatalErrorIn("Mesh was not generated, cannot find reconstructed mesh directory") << abort(FatalError);
    }
    else
    {
        Info<< "---> Mesh found at directory " << angleFound << endl;
    }
}



//----- Test mesh motion with user-defined methodologies

//- List of user-defined diffusion types to test and their minimum mesh duration for testing
DynamicList<word> userDefDiffusionNames(0);
DynamicList<scalar> userDefDiffusionLimits(0);

//--- Append the "default" diffusion type, which will be always tested
userDefDiffusionNames.append(readUserMeshDiff);             //- See "readEngineControlDict.H"
userDefDiffusionLimits.append(GREAT);                        

//--- Append the additional diffusion types to test, with their mimunum mesh durations for testing
userDefDiffusionNames.append(readUserAddMeshDiffNames);     //- See "readEngineControlDict.H"
userDefDiffusionLimits.append(readUserAddMeshDiffLimits);   //- See "readEngineControlDict.H"




//- Initialize max mesh duration as current start-time
//  and relative mesh duration as 0 (maxMeshDuration - iTime).
scalar maxMeshDuration = iTime;
scalar relativeMeshDuration = 0.0;
word diffNameForMaxDuration = "none";
word dynMeshDictForMaxDur = "none";


//- Check, for the current phase, if iTime is a not modifiable start-time
#include "checkNotModifMeshStartTime.H"


//- Test each specified user-defined mesh diffusion methodology
forAll(userDefDiffusionNames, di)
{
    if(relativeMeshDuration < userDefDiffusionLimits[di])
    {
        Info << nl << tab << "Testing " << userDefDiffusionNames[di] << " diffusion type" << nl << endl;

        if(meshTest)
        {
            //Copy the latest time mesh directory to the "meshed crank angle" directory
            cmd = "cp -r " + caseName + "/" + Foam::name(angleFound) + " " + caseName + "/" + Foam::name(iTime);
            Info << "cmd = " << cmd << endl;
            systemc(cmd);

            //Copy sets inside constant/polyMesh directory
            cmd = "cp -r " + caseName + "/" + Foam::name(angleFound) + "/polyMesh/sets " + caseName + "/constant/polyMesh" ;
            Info << "cmd = " << cmd << endl;
            systemc(cmd);   
        }
        
        //Copy the cellMotionU
        cmd = "cp init/0/cellMotionU " + caseName + "/" + Foam::name(iTime);
        Info << "cmd = " << cmd << endl;
        systemc(cmd);
        
        //Copy the dynamicMeshDict for mesh motion
        cmd = "cp constant/dynamicDict/dynamicMeshDict_" + userDefDiffusionNames[di] + "_" +word(enginePhaseName[currentPhase])+" ";
        cmd += caseName+"/constant/dynamicMeshDict";
        Info << "cmd = " << cmd << endl;
        systemc(cmd);

            
        //- Run makeEngineMesh
        cmd = "makeEngineMesh -case " + caseName;
        cmd += " > "+caseName+"/moveMesh.makeEngineMesh." + userDefDiffusionNames[di] + ".log";
        Info << "cmd = " << cmd << endl;
        systemc(cmd);

        cmd = "";

        if(np > 1)
        {              
            //- Run decomposePar
            word cmd2 = "decomposePar";
            cmd2 += " -case "+caseName;
            cmd2 += " -force";
            cmd2 += " > "+caseName+"/moveMesh.decomposePar." + userDefDiffusionNames[di] + ".log";
            Info << "cmd = " << cmd2 << endl;
            systemc(cmd2);
            
                   
            //- Prepare parallel run of moveEngineDynamicMesh
            cmd += " mpirun";

            if(!(userOptionForMpirun == "none"))
            {
                cmd += " "+userOptionForMpirun;
            }
            
            cmd += " -x LD_LIBRARY_PATH -x PATH -x MPI_BUFFER_SIZE -x WM_PROJECT_INST_DIR -x WM_PROJECT_DIR -x WM_PROJECT_VERSION -x FOAM_ETC";
            
            if(hostFile)
            {
                cmd += " -machinefile " + hostName;
            }
            
            cmd += " -np " + Foam::name(np);
        }

        cmd += " moveEngineDynamicMesh";

        if(np > 1)
        {
            cmd += " -parallel";
        }

        cmd += " -case "+caseName;
        cmd += " -startTime " + Foam::name(iTime);
        
        if(meshTest)
        {
            cmd += " -endTime " + Foam::name(iTime+durationToTest);
            cmd += " -writeInterval " + Foam::name(writeIntMovingMesh);
        }
        else
        {
            scalar endTime = -GREAT;
            scalar fTime = std::fmod(iTime, engineCycles.cycleDuration());
            word meshTypePrefix = "case";        

            #include "calcEndTimeMeshDeformation.H"
            
            cmd += " -endTime "+Foam::name(endTime);
            cmd += " -writeInterval 1000"; // not required to write any output
        }
        
        cmd += " -deltaTheta " + Foam::name(dtMovingMesh);
        cmd += " > "+caseName+"/moveMesh.move." + userDefDiffusionNames[di] + ".log";
        Info << "cmd = " << cmd << endl;
        systemc(cmd);
        
        
        //- Read the maximum mesh duration
        IFstream lastValidMeshTime("moveOutput.txt");
        scalar lastTimeMesh;
        lastValidMeshTime.read(lastTimeMesh);

        Info << "---> Last valid mesh at " << lastTimeMesh << " [CAD] with " << userDefDiffusionNames[di] << " diffusion type" << endl;
        
        //- Check if current mesh duration is greater than previous ones.
        //  If yes, store it into "caseName/constant"!
        if(lastTimeMesh > maxMeshDuration)
        {
            maxMeshDuration = lastTimeMesh;
            diffNameForMaxDuration = userDefDiffusionNames[di];
            dynMeshDictForMaxDur = "dynamicMeshDict_"+userDefDiffusionNames[di]+"_"+word(enginePhaseName[currentPhase]);
            
            //- Update max relative mesh duration value
            relativeMeshDuration = maxMeshDuration - iTime;
            relativeMeshDuration = engineCycles.roundScalar(relativeMeshDuration,1,debug);
            
            Info << "---> Updated max mesh duration = " << maxMeshDuration << " [CAD]" << endl;
            Info << "---> Updated max relative mesh duration interval = " << relativeMeshDuration << " [CAD]" << endl;
            
            cmd = "cp moveOutput.txt";
            cmd += " "+caseName+"/constant/"+meshDurationFileName;
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
        }
        
        //- Do final copy/paste/delete operations
        if(meshTest)
        {
            //- Save all moveOutput files in case of meshTest
            cmd = "cp moveOutput.txt";
            cmd += " "+caseName+"/moveOutput_" + userDefDiffusionNames[di] + ".txt";
            Info << "cmd = " << cmd << endl;
            systemc(cmd);

            Info<< "---> Storing all written meshes inside movedMeshes_" << userDefDiffusionNames[di] << " folder for post-processing" << endl;
            
            //-- Move all written meshes and initial mesh inside a dedicated folder for the selcted diffusion type
            //Remove folder if already present
            cmd = "rm -rf "+caseName+"/movedMeshes_"+userDefDiffusionNames[di];
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
            
            //Create folder
            cmd = "mkdir "+caseName+"/movedMeshes_"+userDefDiffusionNames[di];
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
            
            //Move initial mesh
            cmd = "mv "+caseName+"/"+Foam::name(iTime);
            cmd += " "+caseName+"/movedMeshes_"+userDefDiffusionNames[di];
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
            
            //Move all written meshes
            cmd = "mv "+caseName+"/processor*";
            cmd += " "+caseName+"/movedMeshes_"+userDefDiffusionNames[di];
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
            
            //Create constant folder with "polyMesh" and "dynamicMeshDict" to allow complete post-processing
            cmd = "mkdir "+caseName+"/movedMeshes_"+userDefDiffusionNames[di]+"/constant";
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
            
            cmd = "cp -r "+caseName+"/constant/dynamicMeshDict";
            cmd += " "+caseName+"/movedMeshes_"+userDefDiffusionNames[di]+"/constant";
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
            
            cmd = "cp -r "+caseName+"/constant/polyMesh";
            cmd += " "+caseName+"/movedMeshes_"+userDefDiffusionNames[di]+"/constant";
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
            
            //Copy system folder to allow complete post-processing
            cmd = "cp -r "+caseName+"/system";
            cmd += " "+caseName+"/movedMeshes_"+userDefDiffusionNames[di];
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
            
            
            //Force new links generation
            //---> blockMeshDict
            cmd = "ln -sf ../../../../system/meshControl/blockMeshDict";
            cmd += " "+caseName+"/movedMeshes_"+userDefDiffusionNames[di]+"/system/blockMeshDict";
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
            
            //---> functionObjects
            cmd = "ln -sf ../../../../system/functionObjects";
            cmd += " "+caseName+"/movedMeshes_"+userDefDiffusionNames[di]+"/system/functionObjects";
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
            
            //---> meshControl
            cmd = "ln -sf ../../../../system/meshControl";
            cmd += " "+caseName+"/movedMeshes_"+userDefDiffusionNames[di]+"/system/meshControl";
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
            
            //---> numberOfProcessors
            cmd = "ln -sf ../../../../system/numberOfProcessors";
            cmd += " "+caseName+"/movedMeshes_"+userDefDiffusionNames[di]+"/system/numberOfProcessors";
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
            
            //---> surfaceFeaturesDict
            cmd = "ln -sf ../../../../system/include/surfaceFeaturesDict";
            cmd += " "+caseName+"/movedMeshes_"+userDefDiffusionNames[di]+"/system/surfaceFeaturesDict";
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
            
            
            //-- Reconstruct all written meshes inside the dedicated folder for the selcted diffusion type
            cmd = "reconstructPar";
            cmd += " -case "+caseName+"/movedMeshes_"+userDefDiffusionNames[di];
            cmd += " > "+caseName+"/movedMeshes_"+userDefDiffusionNames[di]+"/reconstructPar.log";
            Info << "cmd = " << cmd << endl;
            systemc(cmd);       
            
            //Clean all processors
            cmd = "rm -rf "+caseName+"/movedMeshes_"+userDefDiffusionNames[di]+"/processor*";
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
        }
        else
        {
            Info << "---> Cleaning processors folders" << endl;
            //- Clean processors folders
            cmd = "rm -rf "+caseName+"/processor*";
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
        }
    }
}

cmd = "rm -rf moveOutput.txt";
Info << "cmd = " << cmd << endl;
systemc(cmd);

if(maxMeshDuration > iTime)
{
    //- Save the dynamicMeshDict of the mesh diffusion method which guarantees the maximum mesh duration
    Info<< nl << "---> The mesh diffusivity method which provides the maximum mesh duration is: " << diffNameForMaxDuration << endl;
    Info<< "---> The " << dynMeshDictForMaxDur << " will be used!" << nl << endl;
         
    cmd = "cp constant/dynamicDict/"+dynMeshDictForMaxDur+" ";
    cmd += caseName+"/constant/dynamicMeshDict";
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
    
    //- Update startTime value of next mesh generation
    iTime = maxMeshDuration;
}
else
{
    validMeshDuration = false;
    
    if(meshTest)
    {
        FatalErrorIn("engineDynamicMesh.C/testFvMotionEngineMesh.H")
            << "FAILURE in the MESH MOVEMENT with all user-specified mesh diffusion approaches, namely: '" 
            << userDefDiffusionNames << nl
            << "This is a FAILED MESH-TEST!" << nl << nl
            << "    --> MESH DICTIONARIES MUST BE IMPROVED at Crank Angle = " << iTime << nl << nl
            << exit(FatalError);
    }
    
    if(notModifiableMeshStartTime)
    {
        FatalErrorIn("engineDynamicMesh.C/testFvMotionEngineMesh.H")
            << "FAILURE in the MESH MOVEMENT with all user-specified mesh diffusion approaches, namely: '" 
            << userDefDiffusionNames << nl
            << "This time instant = " << iTime << " CANNOT be MODIFIED because it delimits a phase (engine, injection, etc.)" << nl << nl
            << "    --> MESH DICTIONARIES MUST BE IMPROVED at Crank Angle = " << iTime << nl << nl
            << exit(FatalError);
    }
    else
    {
        Info << nl << "WARNING ---> FAILURE in the MESH MOVEMENT with all user-specified mesh diffusion approaches, namely: '" 
            << userDefDiffusionNames << nl
            << "Check if possible to create a mesh back-in-time." << nl
            << "If not --> MESH DICTIONARIES MUST BE IMPROVED at Crank Angle = " << iTime << nl << endl;
    }
}

 
Info<< "--------------------------------" << endl;

