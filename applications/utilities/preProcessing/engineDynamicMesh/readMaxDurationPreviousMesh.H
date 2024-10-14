// **** Read max validity of previous mesh

// WARNING! ---> Define outside this header file:
// 1) "meshName", for the "prefix" of the mesh name (e.g. "case")
// 2) "maxMeshTimeVal", to select the current mesh-time.
// 3) "prevMeshMaxDuration", to store the maximum duration of the mesh before the current mesh-time.
// 4) "pathForPrevMesh" and "pathForPrevMeshChar", to define the path for the mesh search.

if(debug)
{
    Info << "    Reading the last created mesh with prefix '" << meshName << "' before " << maxMeshTimeVal << " [CAD]" << nl << endl;
}

bool meshDirExists = false;
word lastMeshName = meshName;
scalar lastMeshTimeVal = -1.0;
label meshNameSize = meshName.size();

DIR *dir; 
struct dirent *diread;


if ((dir = opendir(pathForPrevMeshChar)) != nullptr) 
{
    while ((diread = readdir(dir)) != nullptr) 
    {
        if(debug)
        {
            Info << "    foundFile in " << pathForPrevMesh << ": " << diread->d_name << endl;
        }
        
        //- Search for folders starting only with "meshName"
        
        std::string stringMeshName(diread->d_name);
        std::size_t foundMeshNamePrefix = stringMeshName.find(meshName);
        
        if(debug)
        {
            Info << "    After foundMeshNamePrefix = " << foundMeshNamePrefix << " : std::string::npos = " << std::string::npos << endl;
        }
        
        if (foundMeshNamePrefix!=std::string::npos)
        {
            //- Get the mesh time value
            
            //---> First, extract meshTime as string
            
            std::size_t meshTimeIndex = foundMeshNamePrefix;
            
            meshTimeIndex += meshNameSize;
            
            std::string stringMeshTime = stringMeshName.substr(meshTimeIndex);
            
                       
            //---> Then, remove zeros in front of stringMeshTime
            
            stringMeshTime.erase(0, stringMeshTime.find_first_not_of('0'));
            
            
            //---> Finally, convert stringMeshTime to scalar
            
            char* pEnd;
            scalar meshTime = strtod(stringMeshTime.c_str(),&pEnd); 
            
            if(debug)
            {
                Info << "    After meshTimeIndex = " << meshTimeIndex << " : std::string::npos = " << std::string::npos << endl;
                Info << "    stringMeshTime as string = " << stringMeshTime << endl;
                Info << "    stringMeshTime as scalar = " << meshTime << endl;
            }
                           
            
            //- Check if meshTime is later then previous detected last time (lastMeshTimeVal)
            //  and earlier than current time mesh (maxMeshTimeVal)
            
            if
            (
                (meshTime > lastMeshTimeVal)
                &&
                (meshTime < maxMeshTimeVal)
            )
            {   
                meshDirExists = true;
                
                //- Update last mesh time                                           
                lastMeshName = stringMeshName;                    
                lastMeshTimeVal = meshTime;
            }
                     
        }
        
    }
    closedir (dir);
} 
else 
{
    perror ("opendir");
    return EXIT_FAILURE;
}

if(meshDirExists)
{ 
    //- Read last mesh max duration
    fileName inFileName(pathForPrevMesh+lastMeshName+"/constant/"+meshDurationFileName);
    
    IFstream tempTime(inFileName);
    scalar maxMeshDurationRead;
    tempTime.read(maxMeshDurationRead);
    prevMeshMaxDuration = maxMeshDurationRead;
    
    Info << "    ---> Last created mesh before " << maxMeshTimeVal << " [CAD] with prefix '" << meshName << "' found in '" << pathForPrevMesh << "':" << nl
         << "         name = " << lastMeshName << ", with duration = "<< lastMeshTimeVal << " - " << prevMeshMaxDuration << " [CAD]" << nl << endl;
}
else
{
    Info << "    ---> No meshes created before " << maxMeshTimeVal << " [CAD] with prefix '" << meshName << " found in '" << pathForPrevMesh << "'!" << nl << endl;
}



