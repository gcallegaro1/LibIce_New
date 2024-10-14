// **** Handle the case when "caseName" already exists

//---> Check if the folder for the mesh already exist.
//     If yes:
//     -) normal operation: clean it!
//     -) meshTest operation: check if has the moved STL file. 
//                            If yes, clean up but keep createEngineSTLDict_meshTest and STL

bool caseDirExists = dirExist(caseName);
bool STLFileExists(false);

word oldSTLFileName = caseConstantFolder+"/triSurface/geometry.stl";
                
if(caseDirExists)
{
    Info<< "--------------------------------" << endl;
    Info<< tab << "Directory " << caseName << " ALREADY exists!" << endl;
    
    if(meshTest)
    {
        //- Check if "geometry.stl" file exists
        STLFileExists = fileExist(oldSTLFileName);
        
        if(STLFileExists)
        {
            Info<< "---> Backup of 'crankAngle_XXX.stl', 'geometry.stl' and 'createEngineSTLDict_meshTest'" << endl;
            
            cmd = "mkdir "+caseName+"Backup ";
            cmd += caseName+"Backup/constant ";
            cmd += caseName+"Backup/constant/triSurface ";
            cmd += caseName+"Backup/system";
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
            
            cmd = "mv "+caseConstantFolder+"/triSurface/crankAngle_"+angle+".stl ";
            cmd += caseName+"Backup/constant/triSurface";
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
            
            cmd = "mv "+caseConstantFolder+"/triSurface/geometry.stl ";
            cmd += caseName+"Backup/constant/triSurface";
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
            
            cmd = "mv "+caseSystemFolder+"/createEngineSTLDict_meshTest ";
            cmd += caseName+"Backup/system";
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
        }
    }
    
    Info<< "---> Removing directory " << caseName << endl;
    cmd = "rm -rf "+caseName;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
}
