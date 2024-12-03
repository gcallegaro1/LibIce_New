// ****** CHECK if setPressureLaplacian has to be run

if(runSetPressureLaplacian[iMesh] == true)
{
    Info << "--> Detected setPressureLaplacian for case '" << caseName << "'" << endl;
    
    string cmd = "";
    
    word caseNameLaplacian = caseName+"_Laplacian";
    string caseLaplacianConstantFolder = caseNameLaplacian+"/constant";
    string caseLaplacianSystemFolder = caseNameLaplacian+"/system";
    
    //- Set duration and end-time of setPressureLaplacian simulation
    scalar durationSetPL = 20.0;
    durationSetPL = engineCycles.roundScalar(durationSetPL,0,debug);
    scalar endTimeSetPL = caseStartTime + durationSetPL;
    
    //- Set names of setPressureLaplacian simulation
    word startTimeSetPLName = Foam::name(caseStartTime);
    word endTimeSetPLName = Foam::name(endTimeSetPL);
    word durationSetPLName = Foam::name(durationSetPL);
    
    
    
    //1) Create the "Laplacian" case
    Info << "Creating the folder '" << caseNameLaplacian << "'" << endl;
    
    //- Check if caseNameLaplacian dir exist 
    bool caseNameLaplacianFolderExist = engineCycles.dirExist(caseNameLaplacian);
    
    if(caseNameLaplacianFolderExist)
    {
        Info << "Folder '" << caseNameLaplacian << "' already exists! Remove before creating." << endl;
        
        cmd = "rm -rf "+caseNameLaplacian;
        
        label iSetPL0 = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
        if(iSetPL0 != 0)
        {
            Info<< "Error, solver aborted at "
                << cmd << " aborted" << endl;
            return 1;
        }   
    }
    
    cmd = "cp -r "+caseName;
    cmd += " "+caseNameLaplacian;
    
    label iSetPL1 = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
    if(iSetPL1 != 0)
    {
        Info<< "Error, solver aborted at "
            << cmd << " aborted" << endl;
        return 1;
    }
    
    
    
    //2) Copy dictionaries in "Laplacian" case
    Info << "Copying dictionaries in case '" << caseNameLaplacian << "'" << endl;
    cmd = "rm -rf "+caseLaplacianConstantFolder+"/thermophysicalProperties ";
    cmd += caseLaplacianSystemFolder+"/fvSolution ";
    cmd += caseLaplacianSystemFolder+"/controlDict";
    
    label iSetPL2 = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
    if(iSetPL2 != 0)
    {
        Info<< "Error, solver aborted at "
            << cmd << " aborted" << endl;
        return 1;
    }
    
    
    cmd = "cp -r constant/include/setupLaplacian/* ";
    cmd += caseLaplacianConstantFolder;
    
    label iSetPL3 = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
    if(iSetPL3 != 0)
    {
        Info<< "Error, solver aborted at "
            << cmd << " aborted" << endl;
        return 1;
    }
    
    
    cmd = "cp -r system/include/setupLaplacian/* ";
    cmd += caseLaplacianSystemFolder;
    
    label iSetPL4 = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
    if(iSetPL4 != 0)
    {
        Info<< "Error, solver aborted at "
            << cmd << " aborted" << endl;
        return 1;
    }
    
    
    
    //3) Update controlDict dictionary in "Laplacian" case
    Info << "Updating 'controlDict' dictionary in '" << caseLaplacianSystemFolder << "'" << endl;
    
    fileName fileToEdit = caseLaplacianSystemFolder+"/controlDict";
    
    //- 1) startTime
    fileName entryName = "startTime";
    fileName newEntryVal = startTimeSetPLName;
    
    engineCycles.setEntryToDict
                    (
                        fileToEdit,
                        entryName,
                        newEntryVal,
                        writeOnlyCommands,
                        debug
                    );
                    
    //- 2) endTime
    entryName = "endTime";
    newEntryVal = endTimeSetPLName;
    
    engineCycles.setEntryToDict
                    (
                        fileToEdit,
                        entryName,
                        newEntryVal,
                        writeOnlyCommands,
                        debug
                    );
                    
    //- 3) writeInterval
    entryName = "writeInterval";
    newEntryVal = durationSetPLName;
    
    engineCycles.setEntryToDict
                    (
                        fileToEdit,
                        entryName,
                        newEntryVal,
                        writeOnlyCommands,
                        debug
                    );
    
    
    
    //4) Run setPressureLaplacian utility
    Info << "Running the setPressureLaplacian utility" << endl;

    cmd = "setPressureLaplacian -case "+caseNameLaplacian;
    cmd += " > "+caseNameLaplacian+"/setPressureLaplacian.log";

    label iSetPL5 = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
    if(iSetPL5 != 0)
    {
        Info<< "Error, solver aborted at "
            << cmd << " aborted" << endl;
        return 1;
    }
    
    
    
    //5) Backup of previous p and T fields
    Info << "Backup of p and T fields for '" << caseName/startTimeSetPLName << "'" << endl;
    
    cmd = "mv "+caseName+"/"+startTimeSetPLName+"/T ";
    cmd += caseName+"/"+startTimeSetPLName+"/T_pre_Laplacian";
    
    label iSetPL6 = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
    if(iSetPL6 != 0)
    {
        Info<< "Error, solver aborted at "
            << cmd << " aborted" << endl;
        return 1;
    }
    
    
    cmd = "mv "+caseName+"/"+startTimeSetPLName+"/p ";
    cmd += caseName+"/"+startTimeSetPLName+"/p_pre_Laplacian";
    
    label iSetPL7 = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
    if(iSetPL7 != 0)
    {
        Info<< "Error, solver aborted at "
            << cmd << " aborted" << endl;
        return 1;
    }
    
    
    
    //6) Copy new p and T fields
    Info << "Copying new p and T fields from '" << caseNameLaplacian/endTimeSetPLName << "' to '" << caseName/startTimeSetPLName << "'" << endl;
    
    cmd = "cp "+caseNameLaplacian+"/"+endTimeSetPLName+"/T ";
    cmd += caseName+"/"+startTimeSetPLName+"/T";
    
    label iSetPL8 = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
    if(iSetPL8 != 0)
    {
        Info<< "Error, solver aborted at "
            << cmd << " aborted" << endl;
        return 1;
    }
    
    
    cmd = "cp "+caseNameLaplacian+"/"+endTimeSetPLName+"/p ";
    cmd += caseName+"/"+startTimeSetPLName+"/p";
    
    label iSetPL9 = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
    if(iSetPL9 != 0)
    {
        Info<< "Error, solver aborted at "
            << cmd << " aborted" << endl;
        return 1;
    }  
    
}
