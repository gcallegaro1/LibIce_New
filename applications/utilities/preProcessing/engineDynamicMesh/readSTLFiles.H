//***** Read all available STL files
//  -) "pathForSTLFiles": path where STL files are searched
//  -) "detectedSTLFilesNames": word list where detected STL files names are stored

if(debug)
{
    Info << "    Reading all STL files" << nl << endl;
}

const char *pathForSTLFilesChar = (pathForSTLFiles).c_str();

DIR *dir; 
struct dirent *diread;


if ((dir = opendir(pathForSTLFilesChar)) != nullptr) 
{
    while ((diread = readdir(dir)) != nullptr) 
    {
        if(debug)
        {
            Info << "    foundFile in " << pathForSTLFiles << ": " << diread->d_name << endl;
        }
        
        //- Search for STL files only
        
        std::string stringSTLFile(diread->d_name);
        std::size_t foundSTLExt = stringSTLFile.find(".stl");
        
        if(debug)
        {
            Info << "    After foundSTLExt = " << foundSTLExt << " : std::string::npos = " << std::string::npos << endl;
        }
        
        if (foundSTLExt!=std::string::npos)
        {
            //- Store STL file name            
            word STLFileNameI = stringSTLFile;
            detectedSTLFilesNames.append(STLFileNameI);
        }
        
    }
    closedir (dir);
} 
else 
{
    perror ("opendir");
    return EXIT_FAILURE;
}


