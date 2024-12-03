
//* * * Create links from source cycle folder to target post-processing folder
//      for all detected files that are NOT included inside mesh-types folders! 
//      (Hence files outside the simulation, which are sometimes needed).
//      Do it iteratively, inside each detected sub-folder

Info<< tab << "--------------------------------" << endl;
Info<< tab << "EXTRA operation (only once per cycle) --> Start syncronization from source '" << globalMeshPrefix 
    << "' folder to target '" << globalCasePrefix 
    << "' directory for all files/directories outside mesh-cases." << nl << endl;
             
//- Define source path for globalMeshPrefix folder
word pathForFolderI = globalMeshPrefix+"/"; //It must end with "/"

//- Define target path for globalMeshPrefix folder
word targetPathForFolderI = globalCasePrefix+"/";

//- Define dynamic list of sub-folders paths (source and target)
//  and insert first path which needs to be investigated
DynamicList<word> sourceSubFoldersPaths(0);
sourceSubFoldersPaths.append(globalMeshPrefix);

DynamicList<word> targetSubFoldersPaths(0);
targetSubFoldersPaths.append(globalCasePrefix);
        
//- Loop iteratively inside each detected folder,
//  enabling to search only on non-mesh-type folders
label leftPathsNumb = targetSubFoldersPaths.size();
label analyzedSubPaths = -1;
bool searchOnlyOutsideMeshFolders = true;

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

Info << nl << tab << "EXTRA operation (only once per cycle) --> Completed syncronization from source '" << globalMeshPrefix 
     << "' folder to target '" << globalCasePrefix 
     << "' directory for all files/directories outside mesh-cases. Syncronized n."
     << analyzedSubPaths << " sub-folders." << nl << endl;

