// * * * Check if the mesh of the ports need to be created * * * //

bool portsMeshDirExists = false;

//- Read last valid portsMesh (if present)

bool debug = false; //REMOVE when embedded as terminal entry to the utility
bool writeOnlyCommands = false; //REMOVE when embedded as terminal entry to the utility   
{
    word portMeshName = "portsMesh";
    #include "readLastPortsMesh.H"
}


//- Detect latest snappyHexMeshDict for ports

string currPhaseName = word(enginePhaseName[currentPhase]);

word pathForSnappyDicts = "system/meshControl/snappyHexMeshDict/ports/"; //It must end with "/"
const char *pathForSnappyDictsChar = "system/meshControl/snappyHexMeshDict/ports/";

//- --> Read user-defined "snappyHexMeshDict", if available inside "system/meshControl/snappyHexMeshDict/ports" folder
#include "readUserSnappyDicts.H"

//- --> Name and related time of last snappyDict for portsMesh
word lastSnappyDictForPorts = userDefSnappyDict;
word lastSnappyTimeForPorts = userDefSnappyTime;



//- Check if the mesh of the ports need to be created

if(portsMeshDirExists)
{
    Info << nl << "    ---> Check if ports needed to be remeshed" << endl;
    
    word fileNewPath = pathForSnappyDicts+lastSnappyDictForPorts;
    word fileOldPath = lastPortsMeshName+"/system/snappyHexMeshDict";
    word basicFolderPath = lastPortsMeshName;  

    bool identicalDicts = identicalFiles(fileNewPath, fileOldPath, basicFolderPath, true);
    
    if(identicalDicts)
    {
        Info << nl << "    ---> Last portsMesh called '" << lastPortsMeshName << "' is STILL VALID!" << endl;
    }
    else
    {
        Info << nl << "    ---> Last portsMesh called '" << lastPortsMeshName << "' is NO MORE VALID!" << endl;

        lastPortsMeshName = "portsMesh_"+lastSnappyTimeForPorts;
        
        Info << nl << "    ---> New portsMesh will be created in: " << lastPortsMeshName << nl << endl;
        Info << "         Creating '" << lastPortsMeshName << "'" << endl;           
        
        #include "createPortsMesh.H"
    }
}
else
{
    Info << nl << "    ---> Directory '" << lastPortsMeshName << "' NOT existing!" << endl;
    Info << "         Creating '" << lastPortsMeshName << "'" << endl;

    #include "createPortsMesh.H"
}







