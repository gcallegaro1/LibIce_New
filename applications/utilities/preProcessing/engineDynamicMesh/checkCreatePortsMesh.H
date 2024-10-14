// * * * Check if the mesh of the ports needs to be created * * * //

Info << "--------------------------------" << endl;
Info<< tab << "Checking if ports need to be created" << nl << endl;

bool portsMeshDirExists = false;

//- Read last valid portsMesh (if present)

bool debug = false; //REMOVE when embedded as terminal entry to the utility
bool writeOnlyCommands = false; //REMOVE when embedded as terminal entry to the utility   
{
    word portMeshName = "portsMesh";
    if(meshTest)
    {
        portMeshName = "meshTest"+portMeshName;
    }
    
    word pathForPortMesh = globalMeshPrefix+"/"; //It must end with "/"
    const char *pathForPortMeshChar = (pathForPortMesh).c_str();
            
    #include "readLastPortsMesh.H"
}


//- Detect latest snappyHexMeshDict for ports

string currPhaseName = word(enginePhaseName[currentPhase]);

word pathForSnappyDicts = "system/meshControl/snappyHexMeshDict/ports/"; //It must end with "/"
const char *pathForSnappyDictsChar = (pathForSnappyDicts).c_str();

//- --> Read user-defined "snappyHexMeshDict", if available inside "system/meshControl/snappyHexMeshDict/ports" folder
#include "readUserSnappyDicts.H"

//- --> Name and related time of last snappyDict for portsMesh
word lastSnappyDictForPorts = userDefSnappyDict;
word lastSnappyTimeForPorts = userDefSnappyTime;



//- Check if the mesh of the ports need to be created

if(portsMeshDirExists)
{
    Info << "---> Check if ports needed to be remeshed" << endl;
    
    word fileNewPath = pathForSnappyDicts+lastSnappyDictForPorts;
    word fileOldPath = lastPortsMeshName+"/system/snappyHexMeshDict";
    word basicFolderPath = lastPortsMeshName;  

    bool identicalDicts = identicalFiles(fileNewPath, fileOldPath, basicFolderPath, true);
    
    if(identicalDicts)
    {
        Info << "---> Last portsMesh called '" << lastPortsMeshName << "' is STILL VALID!" << endl;
    }
    else
    {
        Info << "---> Last portsMesh called '" << lastPortsMeshName << "' is NO MORE VALID!" << endl;
        
        word portsMeshPrefix = "portsMesh";
                
        if(meshTest)
        {
            portsMeshPrefix = "meshTest"+portsMeshPrefix;
        }
        portsMeshPrefix = globalMeshPrefix+"/"+portsMeshPrefix;
        
        lastPortsMeshName = portsMeshPrefix+"_"+lastSnappyTimeForPorts;
        
        Info << "---> New portsMesh will be created in: " << lastPortsMeshName << endl;
        
        Info<< "--------------------------------" << endl;
        Info<< tab << "Creating '" << lastPortsMeshName << "'" << nl << endl;           
        
        #include "createPortsMesh.H"
    }
}
else
{
    Info<< "---> Directory '" << lastPortsMeshName << "' NOT existing!" << endl;
    Info<< "--------------------------------" << endl;
    Info<< tab << "Creating '" << lastPortsMeshName << "'" << nl << endl;

    #include "createPortsMesh.H"
}







