// **** Create the STL file for the desired mesh

Info << "--------------------------------" << endl;
Info<< tab << "Checking if STL file need to be created " << nl << endl;

//- Check if new/old createEngineSTLDict are identical (if under meshTest condition)

bool identicalCreateEngineSTLDicts = false;

if(meshTest && STLFileExists)
{
    //- Check if "createEngineSTLDict_meshTest" file exists
    word fileNewPath = caseSystemFolder+"/createEngineSTLDict_meshTest";
    word fileOldPath = caseName+"Backup/system/createEngineSTLDict_meshTest";
    word basicFolderPath = caseName+"Backup";  

    identicalCreateEngineSTLDicts = identicalFiles(fileNewPath, fileOldPath, basicFolderPath, true);
}



//- Check if STL file needs to be created (if standard conditions, it will be always created)
if(identicalCreateEngineSTLDicts)
{
    Info << "---> The STL file at " << angleTime << " [CAD] is already available from previous mesh test!" << endl;
    
    //- Move the old crankAngle_XXX.stl file to caseName
    cmd = "mv "+caseName+"Backup/constant/triSurface/crankAngle_"+angle+".stl ";
    cmd += caseConstantFolder+"/triSurface";
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
    
    //- Move the old geometry.stl file to caseName
    cmd = "mv "+caseName+"Backup/constant/triSurface/geometry.stl ";
    cmd += caseConstantFolder+"/triSurface";
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
    
    //- Clean caseNameBackup folder
    cmd = "rm -rf "+caseName+"Backup";
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
}
else
{
    Info << "---> Creating the STL file at " << angleTime << " [CAD]" << endl;

    //- Run createEngineSTL
    cmd = "createEngineSTL -case "+caseName;
    if(meshTest)
    {
        cmd += " -dict system/createEngineSTLDict_meshTest";
    }
    else
    {
        cmd += " -dict system/createEngineSTLDict";
    }
    cmd += " > "+caseName+"/createEngineSTL.log";
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
}


//- Prepare the STL file "standard" name for next mesh generation

cmd = "ln -sf crankAngle_"+angle+".stl ";
cmd += caseConstantFolder+"/triSurface/geometry.stl";
Info << "cmd = " << cmd << endl;
systemc(cmd);


