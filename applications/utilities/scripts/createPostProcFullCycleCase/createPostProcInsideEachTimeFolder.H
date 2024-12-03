// **** MODIFY!! <------

// AZIONI da implementare:
//  1) individuare ogni cartella temporale stampata in questa mesh, AD ESCLUSIONE dell'endTime, iterando da startTime a endTime della mesh corrente
//  2) creare link a tutti i file trovati all'interno
//  3) cercare iterativamente tutte le cartelle all'interno, creare le stesse cartelle nel caso target e creare link a tutti i file all'interno.

//  Cartella polyMesh:
//  a) se NON trovata, crearla e fare link sui files nella cartella "constant" della mesh corrente
//  b) se TROVATA, crearla, fare link a tutti i files all'interno, poi verificare nella cartella "constant"
//      del caso correnete quali file/cartelle ci sono in più e fare link anche a quelle.

Info<< tab << "--------------------------------" << endl;
Info<< tab << "Start syncronizing data from mesh '" 
                << meshName << "' to target folder '"
                << targetCaseName << endl;



//- Detect all available time folders
//  in between startTime (included) and endTime (excluded)

label detectedTimeFolders = 0;

scalar deltaT = 0.1;
scalar smallDeltaT = 0.001;

for
(
    label deltaTimeI = 0; 
    (meshStartTime + (deltaT*deltaTimeI)) < (meshEndTime-smallDeltaT); 
    deltaTimeI++
)
{
    scalar curAngle = meshStartTime + (deltaT*deltaTimeI);
    curAngle = engineCycles.roundScalar(curAngle,1,debug);
    word curAngleName = Foam::name(curAngle);
    
    
    //- Check if angleI folder exists and do operations
    word angleI = meshName+"/"+curAngleName;
    
    bool angleIExists = engineCycles.dirExist(angleI);
    
    if(angleIExists)
    {
        detectedTimeFolders++;
        
        //- Variable for syncronizing "polyMesh" and "constant/polyMesh" folders
        bool syncrMeshToConstant = true;
        
        //* * * Check if target angleI folder exists, otherwise create it!
        
        word targetAngleI = targetCaseName+"/"+curAngleName;
        bool targetAngleIExists = engineCycles.dirExist(targetAngleI);

        if(!targetAngleIExists)
        {
            //- Create target angleI folder
            
            Info<< nl << tab << "Create '" << curAngleName 
                << "' folder inside '" << targetCaseName << "' directory!" << endl;
                
            word postProcFolderPath = targetAngleI;
            
            #include "createPostProcFolder.H"
        }
        else
        {
            Info<< nl << tab << "Updating '" << curAngleName 
                << "' folder inside '" << targetCaseName << "' directory!" << endl;
                
                
            //* * * Check if polyMesh folder already exists.
            //      If yes, it has been previously syncronized with "constant/polyMesh"
            //      folder, hence this operation is no more needed.
            
            //- Define target path for polyMesh folder
            word targetPolyMeshI = targetAngleI+"/polyMesh"; 
            word sourcePolyMeshIConstFolder = meshConstantFolder+"/polyMesh";
                   
            bool targetPolyMeshDirExists = engineCycles.dirExist(targetPolyMeshI);

            if(targetPolyMeshDirExists)
            {
                if(!force)
                {
                    Info<< tab << "--> Already existing '" << targetPolyMeshI 
                        << "' directory! No need to syncronize it with '" 
                        << sourcePolyMeshIConstFolder << "' directory <--" << endl;
                   
                    syncrMeshToConstant = false; 
                }
                else
                {
                     Info<< tab << "--> Already existing '" << targetPolyMeshI 
                        << "' directory, but user forces to syncronize it with '" 
                        << sourcePolyMeshIConstFolder << "' directory <--" << endl;
                }
            }
        }

      
        
        
        //---
        
        Info<< nl << nl << tab << "TIME folder n." << detectedTimeFolders 
            << " - Time = " << curAngleName
            <<" [CAD]" << nl
            << tab << "--> Start syncronization from source '" << angleI 
            << "' folder to target '" << targetAngleI << "' directory." << nl << endl;
                    
        //- CHECK IF PROPERLY CARRIED OUT! ---->
        //1) iterare su tutti i files creando link
        //2) iterare su tutte le cartelle
        //  2.1) se non ne trovo --> uscire
        //  2.2) se ne trovo 1:
        //      2.2.1) salvo path di partenza (DynamicList)
        //      2.2.2) modifico il path di ricerca dentro alla cartella trovata
        //      2.2.3) iterare su tutti i files creando link
        //      2.2.4) iterare su tutte le cartelle
        //          2.2.4.1) se non ne trovo --> ritorno al path precedente
        //          2.2.4.2) se ne trovo 1: riparto col loop aggiungendo 1 path alla DynamicList dei path
        
        //* * * Create links from source to target angleI folder for all detected files
        //      Do it iteratively, inside each detected sub-folder
        
        //- Define source path for angleI folder
        word pathForFolderI = angleI+"/"; //It must end with "/"
        
        //- Define target path for angleI folder
        word targetPathForFolderI = targetAngleI+"/";
        
        //- Define dynamic list of sub-folders paths (source and target)
        //  and insert first path which needs to be investigated
        DynamicList<word> sourceSubFoldersPaths(0);
        sourceSubFoldersPaths.append(angleI);
        
        DynamicList<word> targetSubFoldersPaths(0);
        targetSubFoldersPaths.append(targetAngleI);
                
        //- Loop iteratively inside each detected folder,
        //  disabling to search only on non-mesh-type folders
        label leftPathsNumb = targetSubFoldersPaths.size();
        label analyzedSubPaths = -1;
        bool searchOnlyOutsideMeshFolders = false;
        
        while(leftPathsNumb > 0)
        {
            #include "createLinksToAllFiles.H"
            
            //- Remove first element from list of sub-folders paths
            //  (source and target) as it has been already analyzed
            
            //- Store path that will be removed (as output)
            word alreadyAnalyzedSourcePath = sourceSubFoldersPaths[0];
            word alreadyAnalyzedTargetPath = targetSubFoldersPaths[0];

            if(targetSubFoldersPaths.size() > 1)
            {
                //- Create new empty list to store all elements from 2nd one
                DynamicList<word> sourceToStore(0);
                DynamicList<word> targetToStore(0);
            
                //- Store all elements from 2nd one
                forAll(sourceSubFoldersPaths, indexI)
                {
                    if(indexI > 0)
                    {
                        sourceToStore.append(sourceSubFoldersPaths[indexI]);
                        targetToStore.append(targetSubFoldersPaths[indexI]);
                    }
                }
            
                //- Clear and overwrite original lists.
                sourceSubFoldersPaths.clear();
                targetSubFoldersPaths.clear();
                
                sourceSubFoldersPaths.append(sourceToStore);
                targetSubFoldersPaths.append(targetToStore);
            }
            else
            {
                //- Simply clear original lists, as no more path need to
                //  be analyzed.
                sourceSubFoldersPaths.clear();
                targetSubFoldersPaths.clear();
            }
            
            
            //- Update folder path to analyze
            pathForFolderI = sourceSubFoldersPaths[0]+"/"; //It must end with "/"
            
            //- Update target path to update
            targetPathForFolderI = targetSubFoldersPaths[0]+"/";
        
        
            leftPathsNumb = targetSubFoldersPaths.size();
            analyzedSubPaths++;
            
            
            Info<< tab << "Syncronized all files from source '" << alreadyAnalyzedSourcePath 
                    << "' folder to target '" << alreadyAnalyzedTargetPath << "' directory. Still to syncronize n."
                    << leftPathsNumb << " sub-folders." << endl;           
        }
        
        Info << nl << tab << "--> Completed syncronization from source '" << angleI 
             << "' folder to target '" << targetAngleI << "' directory. Syncronized n."
             << analyzedSubPaths << " sub-folders." << endl;
        
        
        
        //* * * Check polyMesh folder 
        //      (only if not existing before other files syncronization)
        
        if(syncrMeshToConstant)
        {
            //- Define source path for polyMesh folder inside angleI folder and constant folder
            word polyMeshI = angleI+"/polyMesh";
            word polyMeshIConstFolder = meshConstantFolder+"/polyMesh";
            
            //- Define target path for polyMesh folder
            word targetPolyMeshI = targetAngleI+"/polyMesh";
            
            //- Define target path for polyMesh backup folder
            word targetPolyMeshIBackup = targetAngleI+"/polyMeshBAK";
            
            //- Define dynamic list of file names already syncronized inside "polyMesh" folder
            //  and their path (in case nested sub-folder exists). Also "backup" path.
            DynamicList<word> alreadySyncrPolyMeshFiles(0);
            DynamicList<word> alreadySyncrPolyMeshFilesPath(0);
            DynamicList<word> alreadySyncrPolyMeshFilesPathBackup(0);
            
            
            //- Check if target polyMesh folder exists
            bool targetPolyMeshIExists = engineCycles.dirExist(targetPolyMeshI);

            
            if(!targetPolyMeshIExists)
            {
                //- Target polyMesh does not exist: create it!

                Info<< nl << tab << "--> Create 'polyMesh' folder inside '" << targetAngleI << "' directory!" << endl;
                    
                word postProcFolderPath = targetPolyMeshI;
                
                #include "createPostProcFolder.H"
            }
            else
            {
                //- Target polyMesh exists: do a backup of previously 
                //  syncronized files and clean the folder
                
                Info<< nl << tab << "--> Detect previously syncronized files in '"
                    << targetPolyMeshI << "' folder and save them inside '" 
                    << targetPolyMeshIBackup << "' directory!" << nl << endl;
                
                //---> a) Detect all files/folders names already syncronized
                
                //- Define current path of investigation, where files will be detected
                //  and then stored as backup.
                word pathForFolderI = targetPolyMeshI+"/"; //It must end with "/"
                word pathForFolderIBackup = targetPolyMeshIBackup+"/"; //It must end with "/"
                
                word currInvestigatedPath = targetPolyMeshI;
                word currInvestigatedPathBackup = targetPolyMeshIBackup;

                //- Define dynamic list of detected file names and their path (also for backup)
                DynamicList<word> fileNamesInFolderI(0);
                DynamicList<word> fileNamesPathsInFolderI(0);
                DynamicList<word> fileNamesPathsInFolderIBackup(0);
                
                //- Define dynamic list of target paths to investigate 
                //  (the first is "targetPolyMeshI")
                DynamicList<word> targetPathI(0);
                DynamicList<word> targetPathIBackup(0);
                targetPathI.append(currInvestigatedPath);
                targetPathIBackup.append(currInvestigatedPathBackup);
                        
                //- Loop iteratively inside each detected folder
                label leftPathsNumb = targetPathI.size();
                label analyzedSubPaths = -1;
                
                while(leftPathsNumb > 0)
                {            
                    #include "getFilesAndFoldersNamesInFolder.H"
                    
                    //- Remove first element from list of sub-folders paths
                    //  as it has been already analyzed
                    
                    //- Store path that will be removed (as output)
                    word alreadyAnalyzedTargetPath = targetPathI[0];
                    word alreadyAnalyzedBackupPath = targetPathIBackup[0];

                    if(targetPathI.size() > 1)
                    {
                        //- Create new empty list to store all elements from 2nd one
                        DynamicList<word> targetToStore(0);
                        DynamicList<word> backupToStore(0);
                    
                        //- Store all elements from 2nd one
                        forAll(targetPathI, indexI)
                        {
                            if(indexI > 0)
                            {
                                targetToStore.append(targetPathI[indexI]);
                                backupToStore.append(targetPathIBackup[indexI]);
                            }
                        }
                    
                        //- Clear and overwrite original list.
                        targetPathI.clear();
                        targetPathIBackup.clear();
                                           
                        targetPathI.append(targetToStore);
                        targetPathIBackup.append(backupToStore);
                    }
                    else
                    {
                        //- Simply clear original list, as no more path need to
                        //  be analyzed.
                        targetPathI.clear();
                        targetPathIBackup.clear();
                    }
                    
                    //- Update:
                    //  a) folder path to analyze and 
                    //  b) current path of investigation, where files will be detected
                    pathForFolderI = targetPathI[0]+"/"; //It must end with "/"
                    pathForFolderIBackup = targetPathIBackup[0]+"/"; //It must end with "/"
                    
                    currInvestigatedPath = targetPathI[0];
                    currInvestigatedPathBackup = targetPathIBackup[0];
                
                
                    leftPathsNumb = targetPathI.size();
                    analyzedSubPaths++;
                    
                    
                    Info<< tab << "Read all files from '" << alreadyAnalyzedTargetPath << "' directory. Still to analyze n."
                            << leftPathsNumb << " sub-folders." << endl; 
                }
                
                Info << nl << tab << "--> Completed detection of all files inside '" 
                     << targetPolyMeshI << "' directory, nested in n."
                     << analyzedSubPaths << " sub-folders." << endl;
                
                //- Store file names list and their path
                alreadySyncrPolyMeshFiles = fileNamesInFolderI;
                alreadySyncrPolyMeshFilesPath = fileNamesPathsInFolderI;
                alreadySyncrPolyMeshFilesPathBackup = fileNamesPathsInFolderIBackup;
                
                
               
                //---> b) Do a backup of detected files inside polyMesh folder
                string cmd = "cp -r ";
                cmd += targetPolyMeshI+" ";
                cmd += targetPolyMeshIBackup;

                label createPolyMeshBak = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
                if(createPolyMeshBak != 0)
                {
                    Info<< "Error, utility aborted at "
                        << cmd << " aborted" << endl;
                    return 1;
                }
                
                
                
                //---> c) Clean polyMesh folder
                cmd = "rm -rf ";
                cmd += targetPolyMeshI+"/*";

                label cleanPolyMesh = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
                if(cleanPolyMesh != 0)
                {
                    Info<< "Error, utility aborted at "
                        << cmd << " aborted" << endl;
                    return 1;
                }
            }
             
            
            //2) ---> Create links from source ("constant/polyMesh") to target 
            //        polyMesh folder for all detected files.
            //        Do it iteratively, inside each detected sub-folder
            {
                Info << nl << tab << "--> Start syncronization from source '" << polyMeshIConstFolder 
                 << "' folder to target '" << targetPolyMeshI << "' directory." << nl << endl;
                 
                //- Define source path for polyMesh folder
                word pathForFolderI = polyMeshIConstFolder+"/"; //It must end with "/"
                
                //- Define target path for polyMesh folder
                word targetPathForFolderI = targetPolyMeshI+"/";
                
                //- Define dynamic list of sub-folders paths (source and target)
                //  and insert first path which needs to be investigated
                DynamicList<word> sourceSubFoldersPaths(0);
                sourceSubFoldersPaths.append(polyMeshIConstFolder);
                
                DynamicList<word> targetSubFoldersPaths(0);
                targetSubFoldersPaths.append(targetPolyMeshI);
                        
                //- Loop iteratively inside each detected folder,
                //  disabling to search only on non-mesh-type folders
                label leftPathsNumb = targetSubFoldersPaths.size();
                label analyzedSubPaths = -1;
                bool searchOnlyOutsideMeshFolders = false;
                
                while(leftPathsNumb > 0)
                {
                    #include "createLinksToAllFiles.H"
                
                    //- Remove first element from list of sub-folders paths
                    //  (source and target) as it has been already analyzed
                    
                    //- Store path that will be removed (as output)
                    word alreadyAnalyzedSourcePath = sourceSubFoldersPaths[0];
                    word alreadyAnalyzedTargetPath = targetSubFoldersPaths[0];

                    if(targetSubFoldersPaths.size() > 1)
                    {
                        //- Create new empty list to store all elements from 2nd one
                        DynamicList<word> sourceToStore(0);
                        DynamicList<word> targetToStore(0);
                    
                        //- Store all elements from 2nd one
                        forAll(sourceSubFoldersPaths, indexI)
                        {
                            if(indexI > 0)
                            {
                                sourceToStore.append(sourceSubFoldersPaths[indexI]);
                                targetToStore.append(targetSubFoldersPaths[indexI]);
                            }
                        }
                    
                        //- Clear and overwrite original lists.
                        sourceSubFoldersPaths.clear();
                        targetSubFoldersPaths.clear();
                        
                        sourceSubFoldersPaths.append(sourceToStore);
                        targetSubFoldersPaths.append(targetToStore);
                    }
                    else
                    {
                        //- Simply clear original lists, as no more path need to
                        //  be analyzed.
                        sourceSubFoldersPaths.clear();
                        targetSubFoldersPaths.clear();
                    }
                    
                    
                    //- Update folder path to analyze
                    pathForFolderI = sourceSubFoldersPaths[0]+"/"; //It must end with "/"
                    
                    //- Update target path to update
                    targetPathForFolderI = targetSubFoldersPaths[0]+"/";
                
                
                    leftPathsNumb = targetSubFoldersPaths.size();
                    analyzedSubPaths++;
                    
                    
                    Info<< tab << "Syncronized all files from source '" << alreadyAnalyzedSourcePath 
                            << "' folder to target '" << alreadyAnalyzedTargetPath << "' directory. Still to syncronize n."
                            << leftPathsNumb << " sub-folders." << endl;           
                }
                
                Info << nl << tab << "--> Completed syncronization from source '" << polyMeshIConstFolder 
                     << "' folder to target '" << targetPolyMeshI << "' directory. Syncronized n."
                     << analyzedSubPaths << " sub-folders." << endl;
            }
            
            
            //3) ---> Remove all files inside polyMesh folder that where
            //        previously syncronzied and restore previous backup
            label alreadySyncrPolyMeshFilesSize = alreadySyncrPolyMeshFiles.size();
            
            if(alreadySyncrPolyMeshFilesSize > 0)
            {
                Info<< nl << tab << "Restore previously syncronized files from '"
                    << targetPolyMeshIBackup << "' folder to '" 
                    << targetPolyMeshI << "' directory!" << endl;
                    
                forAll(alreadySyncrPolyMeshFiles, fileI)
                {
                    word fileNameI = alreadySyncrPolyMeshFiles[fileI];
                    word filePathI = alreadySyncrPolyMeshFilesPath[fileI];
                    word filePathIBackup = alreadySyncrPolyMeshFilesPathBackup[fileI];
                    
                    
                    //---> a) Check if folder at filePathI exists
                    bool filePathIExists = engineCycles.dirExist(filePathI);

                    if(!filePathIExists)
                    {
                        //---> a) filePathI does not exist: create it!

                        Info<< tab << "Create '" << filePathI << "' directory!" << endl;
                            
                        word postProcFolderPath = filePathI;
                        
                        #include "createPostProcFolder.H"
                    }
                    
                    
                    //---> b) Check if fileI exists
                    word fileFullPathI = filePathI+"/"+fileNameI;
                    bool fileIExists = engineCycles.fileExist(fileFullPathI, verbose);
                    
                    if(fileIExists)
                    {
                        //---> b) fileI exists: remove it!
                        string cmd = "rm -rf ";
                        cmd += fileFullPathI;

                        label removeFileIFromPolyMesh = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
                        if(removeFileIFromPolyMesh != 0)
                        {
                            Info<< "Error, utility aborted at "
                                << cmd << " aborted" << endl;
                            return 1;
                        }
                    }


                    //---> c) Restore fileI from polyMesh backup folder
                    string cmd = "mv ";
                    cmd += filePathIBackup+"/";
                    cmd += fileNameI+" ";
                    cmd += filePathI;

                    label restoreFileIFromPolyMeshBackup = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
                    if(restoreFileIFromPolyMeshBackup != 0)
                    {
                        Info<< "Error, utility aborted at "
                            << cmd << " aborted" << endl;
                        return 1;
                    }
                }
            }
            
            
            //4) ---> Remove polyMesh backup folder
            
            //- Check if polyMesh backup folder exists
            bool targetPolyMeshIBackupExists = engineCycles.dirExist(targetPolyMeshIBackup);
            
            if(targetPolyMeshIBackupExists)
            {
                //- polyMesh backup folder exists: remove it!

                Info<< tab << "Removing '" << targetPolyMeshIBackup << "' folder inside '" 
                    << targetAngleI << "' directory!" << endl;
                    
                string cmd = "rm -rf ";
                cmd += targetPolyMeshIBackup;

                label removePolyMeshIBackup = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);   
                if(removePolyMeshIBackup != 0)
                {
                    Info<< "Error, utility aborted at "
                        << cmd << " aborted" << endl;
                    return 1;
                }
            }
        }        
    }
}

Info<< nl << tab << "Completed syncronizing data from mesh '" 
                << meshName << "' to target folder '"
                << targetCaseName << "'" << endl;
Info<< tab << "---> Set n." 
                << detectedTimeFolders << " time folders." << endl;
                
