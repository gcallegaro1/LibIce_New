// **** MODIFY!! <------

//- Provide:
//
//  1) "pathForFolderI" as the source path of folderI to post-process (It must end with "/")
//  3) "targetPathForFolderI" as the target path of folderI to post-process (It must end with "/")
//  4) "sourceSubFoldersPaths" as a dynamic list of source path to analyzes
//  5) "targetSubFoldersPaths" as a dynamic list of target path to update
//  6) "searchOnlyOutsideMeshFolders" as a bool to operate only on folders that are NOT of mesh-type

if(verbose)
{
    Info<< "--> NOW: source path '" << pathForFolderI 
        << "' and target path '" << targetPathForFolderI << "'" << endl;         
}    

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
        
        //- Check if found file is a directory or not
        word fileIPath = pathForFolderI+fileIName;
        bool isDirFileI = engineCycles.dirExist(fileIPath);
        
        //- Define target path of fileI
        word targetFileIPath = targetPathForFolderI+fileIName;
        
        if(isDirFileI)
        {
            //- fileI is a directory
            
            if
            (
                (fileINameWord != ".")
                &&
                (fileINameWord != "..")
            )
            {
                //- Consider only real folders
                
                bool isDirOfInterest = true;
                
                if(searchOnlyOutsideMeshFolders)
                {
                    wordList meshTypesNames(3);
                    meshTypesNames[0] = "case";
                    meshTypesNames[1] = "closedExhaust";
                    meshTypesNames[2] = "closedIntake";
                    
                    forAll(meshTypesNames, nameI)
                    {
                        word meshTypeNameI = meshTypesNames[nameI];
                        std::size_t foundMeshTypePrefix = fileIName.find(meshTypeNameI);
                        
                        if (foundMeshTypePrefix!=std::string::npos)
                        {
                            isDirOfInterest = false;
                        } 
                    }
                }
                
                
                if(isDirOfInterest)
                {
                
                    //---> Create it in target folder path, if it not exists
                    bool targetFileIPathExist = engineCycles.dirExist(targetFileIPath);
                    
                    if(!targetFileIPathExist)
                    {
                        word postProcFolderPath = targetFileIPath;
                        
                        Info<< tab << "Create '" << fileIName 
                            << "' folder inside '" << targetPathForFolderI << "' directory!" << endl;
                        
                        #include "createPostProcFolder.H"
                    }
                    else
                    {
                        Info<< tab << "Updating '" << fileIName 
                            << "' folder inside '" << targetPathForFolderI << "' directory!" << endl;
                    }
                    
                    
                    
                    //---> Update dynamic lists of source and target folders path to analyze
                    sourceSubFoldersPaths.append(fileIPath);
                    targetSubFoldersPaths.append(targetFileIPath);
                }
            }
        }
        else
        {
            //- fileI is NOT a directory:
            
            //---> Check if fileI exists in target folder
            bool targetFileIExists = engineCycles.fileExist(targetFileIPath, verbose);
            
            if
            (
                (!targetFileIExists)
                ||
                force 
            )
            {
                //---> fileI does not exist or user forces the update:
                //     Create a link to this file inside target folder
                
                string pathToLink = args.rootPath()+"/"+args.caseName()+"/"+fileIPath;
                string pathToTargetFile = targetFileIPath;
                
                #include "createLinkToFile.H"
            }
        }
    }
    closedir (dir);
}

