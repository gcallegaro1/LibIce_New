//- Read the last valid portsMesh

if(debug)
{
    Info << "    Reading the last valid " << portMeshName << nl << endl;
}

scalar lastPortsMeshTime = -1.0;

DIR *dir; 
struct dirent *diread;


if ((dir = opendir(pathForPortMeshChar)) != nullptr) 
{
    while ((diread = readdir(dir)) != nullptr) 
    {
        if(debug)
        {
            Info << "    foundFile in " << pathForPortMesh << ": " << diread->d_name << endl;
        }
        
        //- Search for portsMesh folders only
        
        std::string stringPortsMesh(diread->d_name);
        std::size_t foundPortsMeshPrefix = stringPortsMesh.find(portMeshName);
        
        if(debug)
        {
            Info << "    After foundPortsMeshPrefix = " << foundPortsMeshPrefix << " : std::string::npos = " << std::string::npos << endl;
        }
        
        if (foundPortsMeshPrefix!=std::string::npos)
        {
            //- Detected at least 1 portsMesh
            
            portsMeshDirExists = true;

            
            //- Search for additional portsMesh folders
                
            std::size_t foundUserCA = stringPortsMesh.find("_");
            
            if (foundUserCA!=std::string::npos)
            {
                foundUserCA += 1;
            
                std::string stringUserCA = stringPortsMesh.substr(foundUserCA);
                
                char* pEnd;
                scalar userCA = strtod(stringUserCA.c_str(),&pEnd); 
                
                if(debug)
                {
                    Info << "    After foundUserCA = " << foundUserCA << " : std::string::npos = " << std::string::npos << endl;
                    Info << "    stringUserCA as string = " << stringUserCA << endl;
                    Info << "    stringUserCA as scalar = " << userCA << endl;
                }
                               
                
                //- Check if userCA is later then previous detected last time (lastPortsMeshTime)
                
                if(userCA > lastPortsMeshTime)
                {
                    //- Update last portsMesh name and time
                                                
                    lastPortsMeshName = portMeshName+"_"+stringUserCA;                    
                    lastPortsMeshTime = userCA;
                    
                    //- Provide full path to updated portsMeshName
                    lastPortsMeshName = pathForPortMesh+lastPortsMeshName;
                }
                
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

if(portsMeshDirExists)
{
    Info << "---> Last " << portMeshName << " found in '" << pathForPortMesh << "': " << lastPortsMeshName << endl;
}
else
{
    Info << "---> No " << portMeshName << " found in '" << pathForPortMesh << "': it needs to be created!" << endl;
}

