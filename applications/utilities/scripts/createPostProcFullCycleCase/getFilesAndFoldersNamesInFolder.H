//- Provide:
//
//  1) "pathForFolderI" as the path of folderI where searching files and folders (It must end with "/")
//  2) "targetPathI" as the dynamic list of target paths to investigate
//  3) "fileNamesInFolderI" as the dynamic list of detected file names
//  4) "fileNamesPathsInFolderI" as the dynamic list of path for the detected file names
//  5) "currInvestigatedPath" as "pathForFolderI" without the final "/"
//  6) "pathForFolderIBackup" as the path of folderI where found files will be stored (It must end with "/")
//  7) "targetPathIBackup" as the dynamic list of backup of target paths to investigate
//  8) "fileNamesPathsInFolderIBackup" as the dynamic list of path for the detected file names
//  9) "currInvestigatedPathBackup" as "pathForFolderIBackup" without the final "/"

const char *pathForFolderIChar = (pathForFolderI).c_str();    
    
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
            
            //- Define path of file and its backup
            word fileIPath = pathForFolderI+fileIName;
            word fileIPathBackup = pathForFolderIBackup+fileIName;

            //- Check if found file is a directory or not
            bool isDirFileI = engineCycles.dirExist(fileIPath);
            
            if(isDirFileI)
            {
                //- fileI is a directory --> store its path to look inside it afterwards
                targetPathI.append(fileIPath);
                targetPathIBackup.append(fileIPathBackup);              
            }
            else
            {
                //- fileI is a standard file --> store name and path
                fileNamesInFolderI.append(fileIName);
                fileNamesPathsInFolderI.append(currInvestigatedPath);
                fileNamesPathsInFolderIBackup.append(currInvestigatedPathBackup);
            }
        }
    }
    closedir (dir);
}   
