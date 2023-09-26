// **** Check if create the TEST MESH of the PORTS

Info<< "--------------------------------" << endl;
Info<< "    Checking if the mesh of the ports is already available or it has to be created" << nl << endl;


bool portsMeshDirExists = false;

//- Read last valid portsMesh (if present) 
{
    word portMeshName = "portsMeshTest";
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
    if(preservePortsMesh)
    {
        Info << nl << "    ---> Check if ports needed to be remeshed" << nl << endl;
        
        word fileNewPath = pathForSnappyDicts+lastSnappyDictForPorts;
        word fileOldPath = lastPortsMeshName+"/system/snappyHexMeshDict";
        word basicFolderPath = lastPortsMeshName;  

        bool identicalDicts = identicalFiles(fileNewPath, fileOldPath, basicFolderPath, debug);
        
        if(identicalDicts)
        {
            Info << "--------------------------------" << endl;
            Info << "    Directory " << lastPortsMeshName << " is STILL VALID! " << endl;
        }
        else
        {
            Info << "--------------------------------" << endl;
            Info << "    Directory " << lastPortsMeshName << " is NO MORE VALID! " << endl;
            
            lastPortsMeshName = "portsMeshTest_"+lastSnappyTimeForPorts;
            
            Info<< "--------------------------------" << endl;
            Info << "    Creating case " << lastPortsMeshName << endl;           
            
            //- Copy files and dicts necessary for the desired mesh test
            #include "copyFilesAndDictsForPortsMeshTest.H"
            
            //- Create the portsMesh test
            #include "createPortsMeshTest.H"
        }
    }
    else
    {
        Info << "--------------------------------" << endl;
        Info << "    Directory " << lastPortsMeshName << " ALREADY EXIST! " << endl;
        
        //- Clean from previous snappyHexMesh test
        #include "cleanPortsMeshTest.H"
        
        //- Create the portsMesh test
        #include "createPortsMeshTest.H"
    }
}
else
{
    Info << "--------------------------------" << endl;
    Info << "    Directory " << lastPortsMeshName << " NOT existing! " << endl;
    Info<< "--------------------------------" << endl;
    Info << "    Creating case " << lastPortsMeshName << endl;
    
    //- Copy files and dicts necessary for the desired mesh test   
    #include "copyFilesAndDictsForPortsMeshTest.H"
    
    //- Create the portsMesh test
    #include "createPortsMeshTest.H"
}


Info<< "--------------------------------" << endl;
