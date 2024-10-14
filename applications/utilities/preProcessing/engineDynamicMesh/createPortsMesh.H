// * * Create the mesh of the ports

//- Define constant and system folders of last valid portsMesh
string lastPortsMeshConstantFolder = lastPortsMeshName+"/constant";
string lastPortsMeshSystemFolder = lastPortsMeshName+"/system";

//- Copy files and dicts
#include "copyFilesAndDictsCreatePortsMesh.H"



{
    Info << "--------------------------------" << endl;
    Info << tab << "Start '" << lastPortsMeshName << "' mesh generation" << nl << endl;

    //- Update mesh names according to local closed manifold
    word caseName = lastPortsMeshName;
    
    //- Run blockMesh
    #include "runBlockMesh.H"

    //- Run surfaceFeatures
    #include "runSurfaceFeatures.H"

    //- Run snappyHexMesh in parallel
    #include "runParSnappyHexMesh.H"
    
    Info << nl << tab << "Completed '" << lastPortsMeshName << "' mesh generation" << endl;
    Info << "--------------------------------" << endl;
    Info << tab << "Start '" << lastPortsMeshName << "' mesh manipulation" << nl << endl;
    
    //- Run renumberMesh
    #include "runRenumberMesh.H"
    
    //- Run changeDictionary //<-- If needed, un-comment and copy changeDictionaryDict in "copyFilesAndDictsCreatePortsMesh.H"
    //#include "runChangeDictionary.H"
    
    //- Do we need to do topoSet? If yes, do it here!
    
    //- Run createPatch //<-- If needed, un-comment and copy createPatchDict in "copyFilesAndDictsCreatePortsMesh.H"
    //#include "runCreatePatch.H"
    
    Info << nl << tab << "Completed '" << lastPortsMeshName << "' mesh manipulation" << endl;
    Info << "--------------------------------" << endl;
}


