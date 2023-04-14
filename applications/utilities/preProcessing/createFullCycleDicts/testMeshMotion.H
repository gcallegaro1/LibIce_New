 // **** testing mesh motion utility
 
Info<< "--------------------------------" << endl;
Info<< "    Running moveEngineTopoMesh utility on final mesh to check the the mesh validity for: " 
    << durationToTest << " [CAD], start is : " << iTime << " [CAD], end is : " << iTime+durationToTest << " [CAD]"  << nl << endl;


if(!moveEngineTopoMeshTMM)
{
    Info<< "    ---> Creating moveOutput.txt file for detecting mesh validity" << nl << endl;
    
    //- Create "moveOutput.txt" file for detecting maximum mesh duration
    //  and write the Crank Angle for which the initial mesh was generated
    std::fstream moveFile;
    moveFile.open ("moveOutput.txt",std::fstream::out | std::fstream::trunc);
    moveFile << iTime <<" " << "\n" ;
    moveFile.close();
}


Info<< "    ---> Creating patches on latest time mesh" << nl << endl;

//- Run createPatch to have the consistency with respect to cellMotionU
cmd = "createPatch -case "+caseName;
cmd += " -overwrite";
cmd += " -dict system/createPatchDict";
cmd += " > "+caseName+"/createPatch.log";
systemc(cmd,debug,writeOnlyCommands);


//- Create the baffles for ports coupling
if(intakePorts && createBafflesBeforeMeshMotion && createBafflesTest)
{
    //Create baffles only during intake and overlap, because intakePorts only are present
    if((currentPhase == INTAKE) || (currentPhase == OVERLAP))
    {
        #include "createBaffles.H"    
    }          
}


#include "createTime.H"

Info<< "    ---> Searching for latest time mesh directory" << nl << endl;

scalar startAngle = runTime.deltaTValue();  //deltaTValue on controlDict is the 1st printed mesh time
scalar deltaAngle = runTime.deltaTValue();
scalar angleFound = -GREAT;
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
    Info<< "    ---> Mesh found at directory " << angleFound << nl << endl;
}


//- Test both "uniform" and "inversePD" mesh motion methodologies
wordList diffusionNames(2);
diffusionNames[0] = "uniform";
diffusionNames[1] = "inversePD";

forAll(diffusionNames, di)
{

    Info << "    ---> Testing " << diffusionNames[di] << " diffusion type" << nl << endl;

    //Copy the latest time mesh directory to the "meshed crank angle" directory
    cmd = "cp -r " + caseName + "/" + Foam::name(angleFound) + " " + caseName + "/" + Foam::name(iTime);
    systemc(cmd, debug, writeOnlyCommands);

    //Copy sets inside constant/polyMesh directory
    cmd = "cp -r " + caseName + "/" + Foam::name(angleFound) + "/polyMesh/sets " + caseName + "/constant/polyMesh" ;
    systemc(cmd, debug, writeOnlyCommands);
    
    //Copy the dynamicMeshDict for mesh motion
    cmd = "cp init/constant/dynamicDict/dynamicMeshDict_" + diffusionNames[di] + "_" +word(enginePhaseName[currentPhase])+" ";
    cmd += caseName+"/constant/dynamicMeshDict";
    systemc(cmd, debug, writeOnlyCommands);

    //Copy the cellMotionU
    cmd = "cp init/0/cellMotionU " + caseName + "/" + Foam::name(iTime);
    systemc(cmd, debug, writeOnlyCommands);

        
    //- Run makeEngineMesh
    cmd = "makeEngineMesh -case " + caseName;
    cmd += " > "+caseName+"/moveMesh.makeEngineMesh." + diffusionNames[di] + ".log";
    systemc(cmd, debug, writeOnlyCommands);

    cmd = "";

    if(np > 1)
    {              
        //- Run decomposePar
        word cmd2 = "decomposePar";
        cmd2 += " -case "+caseName;
        cmd2 += " -force";
        cmd2 += " > "+caseName+"/moveMesh.decomposePar." + diffusionNames[di] + ".log";
        systemc(cmd2,debug,writeOnlyCommands);
        
               
        //- Prepare parallel run of moveEngineTopoMesh
        cmd += " mpirun ";
        
        if(hostFile)
        {
            cmd += " -machinefile " + hostName;
        }
        
        cmd += " -np " + Foam::name(np);
    }


    //- Run moveEngineTopoMesh if selected, otherwise moveEngineDynamicMesh by default (as in fullCycle mesh generation)
    if(moveEngineTopoMeshTMM)
    {
        cmd += " moveEngineTopoMesh";
    }
    else
    {
        cmd += " moveEngineDynamicMesh";
    }

    if(np > 1)
    {
        cmd += " -parallel";
    }

    cmd += " -case "+caseName;
    cmd += " -startTime " + Foam::name(iTime);
    cmd += " -endTime " + Foam::name(iTime+durationToTest);
    cmd += " -deltaTheta " + Foam::name(dtMovingMesh);

    cmd += " > "+caseName+"/moveMesh.move." + diffusionNames[di] + ".log";
    systemc(cmd,debug,writeOnlyCommands);
    

    if(!moveEngineTopoMeshTMM)
    {
        IFstream lastValidMeshTime("moveOutput.txt");
        scalar lastTimeMesh;
        lastValidMeshTime.read(lastTimeMesh);
        cmd = "cp moveOutput.txt";
        cmd += " "+caseName+"/moveOutput_" + diffusionNames[di] + ".txt";
        systemc(cmd,debug,writeOnlyCommands);
        
        Info << "    ---> Last valid mesh at " << lastTimeMesh << " [CAD] with " << diffusionNames[di] << " diffusion type" << nl << endl;
    }
    
    
    Info<< "    ---> Storing all written meshes inside movedMeshes_" << diffusionNames[di] << " folder for post-processing" << nl << endl;
    
    //-- Move all written meshes and initial mesh inside a dedicated folder for the selcted diffusion type
    //Remove folder if already present
    cmd = "rm -rf "+caseName+"/movedMeshes_"+diffusionNames[di];
    systemc(cmd,debug,writeOnlyCommands);
    
    //Create folder
    cmd = "mkdir "+caseName+"/movedMeshes_"+diffusionNames[di];
    systemc(cmd,debug,writeOnlyCommands);
    
    //Move initial mesh
    cmd = "mv "+caseName+"/"+Foam::name(iTime);
    cmd += " "+caseName+"/movedMeshes_"+diffusionNames[di];
    systemc(cmd,debug,writeOnlyCommands);
    
    //Move all written meshes
    cmd = "mv "+caseName+"/processor*";
    cmd += " "+caseName+"/movedMeshes_"+diffusionNames[di];
    systemc(cmd,debug,writeOnlyCommands);
    
    //Create constant folder with "polyMesh" and "dynamicMeshDict" to allow complete post-processing
    cmd = "mkdir "+caseName+"/movedMeshes_"+diffusionNames[di]+"/constant";
    systemc(cmd,debug,writeOnlyCommands);
    
    cmd = "cp -r "+caseName+"/constant/dynamicMeshDict";
    cmd += " "+caseName+"/movedMeshes_"+diffusionNames[di]+"/constant";
    systemc(cmd,debug,writeOnlyCommands);
    
    cmd = "cp -r "+caseName+"/constant/polyMesh";
    cmd += " "+caseName+"/movedMeshes_"+diffusionNames[di]+"/constant";
    systemc(cmd,debug,writeOnlyCommands);
    
    //Copy system folder to allow complete post-processing
    cmd = "cp -r "+caseName+"/system";
    cmd += " "+caseName+"/movedMeshes_"+diffusionNames[di];
    systemc(cmd,debug,writeOnlyCommands);
    
    //-- Reconstruct all written meshes inside the dedicated folder for the selcted diffusion type
    cmd = "reconstructPar";
    cmd += " -case "+caseName+"/movedMeshes_"+diffusionNames[di];
    cmd += " > "+caseName+"/movedMeshes_"+diffusionNames[di]+"/reconstructPar.log";
    systemc(cmd,debug,writeOnlyCommands);
    
    //Clean all processors
    cmd = "rm -rf "+caseName+"/movedMeshes_"+diffusionNames[di]+"/processor*";
    systemc(cmd,debug,writeOnlyCommands);
}

if(!moveEngineTopoMeshTMM)
{    
    cmd = "rm -rf moveOutput.txt";
    systemc(cmd,debug,writeOnlyCommands);
}

 
Info<< "--------------------------------" << endl;

