// **** Read validity range of next mesh of typeI (namely, of a specified meshPrefix)

// WARNING! ---> Define outside this header file:
// 1) "meshName", for the "prefix" of the mesh name (e.g. "case")
// 2) "minMeshTimeVal", to select the current mesh-time above this value.
// 3) "maxDurationMeshI", to store the maximum duration of the mesh before the current mesh-time.
// 4) "overallStartTime", to find the mesh-time including the overallStartTime.
// 5) "pathForNextMesh" and "pathForNextMeshChar", to define the path for the mesh search.

if(debug)
{
    Info << "    Reading the first created mesh with prefix '" << meshName << "' after " << minMeshTimeVal << " [CAD]" << nl << endl;
}

bool meshDirExists = false;
word lastMeshName = meshName;
scalar lastMeshTimeVal = GREAT;
scalar minTimeShift = 0.0;
label meshNameSize = meshName.size();

DIR *dir; 
struct dirent *diread;


if ((dir = opendir(pathForNextMeshChar)) != nullptr) 
{
    while ((diread = readdir(dir)) != nullptr) 
    {
        if(debug)
        {
            Info << "    foundFile in " << pathForNextMesh << ": " << diread->d_name << endl;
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
            char* pEnd;
            std::string stringMeshTime;
            scalar meshTime = 0; 
            
            //- Choose among different mesh writing
            
            std::size_t foundAngAfterLine = stringMeshName.find("_");
            
            if (foundAngAfterLine!=std::string::npos)
            {
                //- Case where angle is after "_"
                
                foundAngAfterLine += 1;
            
                stringMeshTime = stringMeshName.substr(foundAngAfterLine);
                
                if(debug)
                {
                    Info << "    After foundAngAfterLine = " << foundAngAfterLine << " : std::string::npos = " << std::string::npos << endl;
                }
            }
            else
            {
                //- Case where angle is after meshPrefix with zeros in front
                
                //---> First, extract meshTime as string
            
                std::size_t meshTimeIndex = foundMeshNamePrefix;
                
                meshTimeIndex += meshNameSize;
                
                stringMeshTime = stringMeshName.substr(meshTimeIndex);
                
                           
                //---> Then, remove zeros in front of stringMeshTime
                
                stringMeshTime.erase(0, stringMeshTime.find_first_not_of('0'));
                
                if(debug)
                {
                    Info << "    After meshTimeIndex = " << meshTimeIndex << " : std::string::npos = " << std::string::npos << endl;
                }
            }
            
            //---> Finally, convert stringMeshTime to scalar
            meshTime = strtod(stringMeshTime.c_str(),&pEnd); 
            
            if(debug)
            {
                Info << "    stringMeshTime as string = " << stringMeshTime << endl;
                Info << "    stringMeshTime as scalar = " << meshTime << endl;
            }
                           
            
            //- Check if meshTime is before then previous iteration mesh time (lastMeshTimeVal)
            //  and later than previously detected time mesh (minMeshTimeVal)
            
            if
            (
                (meshTime < (lastMeshTimeVal + minTimeShift))
                &&
                (meshTime > minMeshTimeVal)
            )
            {
                scalar relMeshTimeToStart = overallStartTime - meshTime;
         
                if(relMeshTimeToStart > (-tol))
                {
                    //- Update minMeshTimeVal if meshTime below startTime 
                    //  and jump this mesh (1st time finding meshes).
                    minMeshTimeVal = meshTime;
                    minTimeShift = relMeshTimeToStart+tol;
                }
                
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
    //return EXIT_FAILURE;
    return;
}

if(meshDirExists)
{ 
    //- Read last mesh max duration
    fileName inFileName(pathForNextMesh+lastMeshName+"/constant/"+meshDurationFileName);
    
    IFstream tempTime(inFileName);
    scalar maxMeshDurationRead;
    tempTime.read(maxMeshDurationRead);
    maxDurationMeshI = maxMeshDurationRead;
    
    if(debug)
    {
        Info << "    ---> First created mesh after " << minMeshTimeVal << " [CAD] with prefix '" << meshName << "' found in '" << pathForNextMesh << "':" << nl
             << "         name = " << lastMeshName << ", with duration = "<< lastMeshTimeVal << " - " << maxDurationMeshI << " [CAD]" << nl << endl;
    }
}
else
{
    if(debug)
    {
        Info << "    ---> No meshes created after " << minMeshTimeVal << " [CAD] with prefix '" << meshName << " found in '" << pathForNextMesh << "'!" << nl << endl;
    }
}



