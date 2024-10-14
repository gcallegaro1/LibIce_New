//- Read the last valid closedManIMesh

if(debug)
{
    Info << "    Reading the last valid " << closedManIMeshName << nl << endl;
}

scalar lastClosedManIMeshTime = -1.0;

DIR *dir; 
struct dirent *diread;


if ((dir = opendir(pathForClosedManifoldMeshChar)) != nullptr) 
{
    while ((diread = readdir(dir)) != nullptr) 
    {
        if(debug)
        {
            Info << "    foundFile in " << pathForClosedManifoldMesh << ": " << diread->d_name << endl;
        }
        
        //- Search for closedManIMesh folders only
        
        std::string stringClosedManIMesh(diread->d_name);
        std::size_t foundClosedManIMeshPrefix = stringClosedManIMesh.find(closedManIMeshName);
        
        if(debug)
        {
            Info << "    After foundClosedManIMeshPrefix = " << foundClosedManIMeshPrefix << " : std::string::npos = " << std::string::npos << endl;
        }
        
        if (foundClosedManIMeshPrefix!=std::string::npos)
        {
            //- Detected at least 1 closedManIMesh
            
            closedManIDirExists = true;

            
            //- Search for additional closedManIMesh folders
                
            std::size_t foundUserCA = stringClosedManIMesh.find("_");
            
            if (foundUserCA!=std::string::npos)
            {
                foundUserCA += 1;
            
                std::string stringUserCA = stringClosedManIMesh.substr(foundUserCA);
                
                char* pEnd;
                scalar userCA = strtod(stringUserCA.c_str(),&pEnd); 
                
                if(debug)
                {
                    Info << "    After foundUserCA = " << foundUserCA << " : std::string::npos = " << std::string::npos << endl;
                    Info << "    stringUserCA as string = " << stringUserCA << endl;
                    Info << "    stringUserCA as scalar = " << userCA << endl;
                }
                               
                
                //- Check if userCA is later then previous detected last time (lastClosedManIMeshTime)
                
                if(userCA > lastClosedManIMeshTime)
                {
                    //- Update last closedManIMesh name and time
                                                
                    lastClosedManIMeshName = closedManIMeshName+"_"+stringUserCA;                    
                    lastClosedManIMeshTime = userCA;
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

if(closedManIDirExists)
{
    //- Read last mesh max duration
    fileName inFileName(pathForClosedManifoldMesh+lastClosedManIMeshName+"/constant/"+meshDurationFileName);
    
    IFstream tempTime(inFileName);
    scalar maxMeshDurationRead;
    tempTime.read(maxMeshDurationRead);
    maxDurationClosedManIMesh = maxMeshDurationRead;
    
    Info<< "---> Last " << closedManIMeshName << " found in '" << pathForClosedManifoldMesh << "': " << lastClosedManIMeshName 
        << " with max duration = "<< maxDurationClosedManIMesh << " [CAD]" << endl;
}
else
{
    Info<< "---> No " << closedManIMeshName << " found in '" << pathForClosedManifoldMesh << "': it needs to be created!" << endl;
}

