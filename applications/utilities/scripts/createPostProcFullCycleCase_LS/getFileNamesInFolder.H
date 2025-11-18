//- Provide:
//
//  1) "pathForFolderI" as the path of folderI where searching files (It must end with "/")
//  2) "pathForFolderIChar" as the "const char" value of "pathForFolderI"
//  3) "fileNamesInFolderI" as the dynamic list of detected file names
    
    
DIR *dir; 
struct dirent *diread;


if ((dir = opendir(pathForFolderIChar)) != nullptr) 
{
    while ((diread = readdir(dir)) != nullptr) 
    {
        if(debug)
        {
            Info << "    foundFile in " << pathForFolderI << ": " << diread->d_name << endl;
        }
 
        std::string fileIName(diread->d_name);
        word fileINameWord = fileIName;
        
        if
        (
            (fileINameWord != ".")
            &&
            (fileINameWord != "..")
        )
        {
            //- Consider only real files/folders
            
            fileNamesInFolderI.append(fileIName);
        }
    }
    closedir (dir);
}   
