// **** Handle the case when "caseName" already exists

//---> Check if the folder for the mesh already exist.
//     If yes:
//     -) normal operation: clean it!
//     -) meshTest operation: check if has the moved STL file. 
//                            If yes, clean up but keep the STL

bool caseDirExists = dirExist(caseName);


//- Variables for the engine STL file
bool STLFileExists(false);
word oldSTLFileName = caseConstantFolder+"/triSurface/geometry.stl";


//- Detect all previously generated STL files for mesh refinement
DynamicList<word> oldSTLMeshRefFileNameList(0);

                
if(caseDirExists)
{
    Info<< "--------------------------------" << endl;
    Info<< tab << "Directory " << caseName << " ALREADY exists!" << endl;
    
    if(meshTest)
    {
        //- Check if "geometry.stl" file exists
        STLFileExists = fileExist(oldSTLFileName, verbose);
        
        if(STLFileExists)
        {
            //Info<< "---> Backup of 'crankAngle_XXX.stl', 'geometry.stl' and 'createEngineSTLDict_meshTest'" << endl; //<------- DEPRECATED entries - TO BE REMOVED!!
            Info<< "---> Backup of 'crankAngle_XXX.stl' and 'geometry.stl'" << endl;
            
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
            
            /* //<------- DEPRECATED entries - TO BE REMOVED!!
            cmd = "mv "+caseSystemFolder+"/createEngineSTLDict_meshTest ";
            cmd += caseName+"Backup/system";
            Info << "cmd = " << cmd << endl;
            systemc(cmd);
            *///<------- DEPRECATED entries - TO BE REMOVED!!
        
        
        
            //- Check for previously generated STL files for mesh refinement
            //  ONLY if the engineSTL file is already available
            DynamicList<word> detectedSTLFilesNames(0);
            word pathForSTLFiles = caseConstantFolder+"/triSurface/";

            bool debug = false; //REMOVE when embedded as terminal entry to the utility
            bool writeOnlyCommands = false; //REMOVE when embedded as terminal entry to the utility 
             
            #include "readSTLFiles.H"
            
            //- Store all file names except:
            //  -) "geometry.stl"
            //  -) "crankAngle_"+angle+".stl"
            forAll(detectedSTLFilesNames, fileI)
            {
                word STLNameI = detectedSTLFilesNames[fileI];
                
                if
                (
                    (STLNameI != "geometry.stl")
                    &&
                    (STLNameI != "crankAngle_"+angle+".stl")
                )
                {
                    oldSTLMeshRefFileNameList.append(STLNameI);
                }
            }
            
            if(oldSTLMeshRefFileNameList.size() > 0)
            {
                Info<< "---> Backup of the following STL files for mesh refinement: " 
                    << oldSTLMeshRefFileNameList << endl;
            }

            //- Backup of detected STL files for mesh refinement
            forAll(oldSTLMeshRefFileNameList, fileI)
            {
                word STLNameI = oldSTLMeshRefFileNameList[fileI];
                
                cmd = "mv "+caseConstantFolder+"/triSurface/"+STLNameI+" ";
                cmd += caseName+"Backup/constant/triSurface";
                Info << "cmd = " << cmd << endl;
                systemc(cmd);
            }
        }
        
    }
    
    Info<< "---> Removing directory " << caseName << endl;
    cmd = "rm -rf "+caseName;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
}
