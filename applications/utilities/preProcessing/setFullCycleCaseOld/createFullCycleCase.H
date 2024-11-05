// **** Check if case exists, then copy mesh and finally all data from the template folder

Info<< "--------------------------------" << endl;
Info<< "    Create the fullCycleCase" << nl << endl;

Info<< "    ---> Check if fullCycleCase already exists" << nl << endl;

bool caseDirExists = dirExist(caseName);

if(caseDirExists && createNewCase)
{
    FatalError  << "    --> Cannot create a new fullCycleCase, because directory '" << caseName << "' already exists!" << nl
                << "        Please disable 'createNewCase' entry or delete '" << caseName << "' directory."
                << abort(FatalError) << endl;
}
else if(!caseDirExists && createNewCase)
{
    Info << "    --> Case directory " << caseName << " does not exist: creating the case from mesh at path " << meshPath << nl << endl;

    string createCaseDir = "mkdir "+caseName;
    label iRun0 = runCommand(createCaseDir, test);

    if(iRun0 != 0)
    {
        Info << "Error running\n" << createCaseDir << "\nAborted" << endl;
        return 1;
    }
}
else if(!caseDirExists && !createNewCase)
{
    FatalError  << "    --> Not specified to create the case and directory '" << caseName << "' does not exist!" << nl
                << "        Please enable 'createNewCase' entry."
                << abort(FatalError) << endl;
}
else
{
    Info << "    ---> fullCycleCase directory is " << caseName << endl;
}



if(createNewCase)
{
    Info<< nl << "    ---> Copying the mesh" << nl << endl;
    
    word rsyncOpt = "-Pavzq";
    
    if(debug)
    {
        rsyncOpt = "-Pavz";
    }
    
    
    string copyConstant = "rsync "+rsyncOpt+" "+meshPath+"/constant "+caseName;
    label iRun0 = runCommand(copyConstant, test);
    
    string copySystem = "rsync "+rsyncOpt+" "+meshPath+"/system "+caseName;
    label iRun1 = runCommand(copySystem, test);
    
    
    //- Copy all available meshes
    
    label copiedMeshes = 0;
    scalar deltaT = 0.1;
    scalar smallDeltaT = 0.001;
    
    for
    (
        label deltaTimeI = 0; 
        (startTime + (deltaT*deltaTimeI)) < (endTime+smallDeltaT); 
        deltaTimeI++
    )
    {
        scalar curAngle = startTime + (deltaT*deltaTimeI);
        curAngle = roundScalar(curAngle,1,debug);
        
        word angle = Foam::name(curAngle);
        scalar caseStartTime = curAngle;
        
        #include "getCaseName.H"
              
        word meshNameI = "case"+angle;
        
        bool meshIExists = dirExist(meshPath+"/"+meshNameI);
        
        if(meshIExists)
        {
            string copyCaseI = "rsync "+rsyncOpt+" "+meshPath+"/"+meshNameI;
            copyCaseI += " --exclude constant/triSurface";
            copyCaseI += " --exclude constant/dynamicDict";
            copyCaseI += " --exclude "+Foam::name(curAngle)+"/*";
            copyCaseI += " "+caseName;
            
            label iRunI = runCommand(copyCaseI, test); 
            
            copiedMeshes++;
        } 
    }
    
    Info<< nl << "    ---> Copied n." << copiedMeshes << " meshes" << nl << endl;
}


{
    Info<< nl << "    ---> Copying files and dictionaries to set the fullCycleCase" << nl << endl;
    
    string copyCaseSetup = "cp -r "+caseSetupName+"/* "+caseName;
    label iRun0 = runCommand(copyCaseSetup, test); 
}  
 
  

