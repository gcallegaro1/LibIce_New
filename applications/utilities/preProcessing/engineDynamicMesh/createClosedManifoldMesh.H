// * * Create the mesh of a closed manifold

//- Define constant and system folders of last valid closed manifold
string lastClosedManIMeshConstantFolder = lastClosedManIMeshName+"/constant";
string lastClosedManIMeshSystemFolder = lastClosedManIMeshName+"/system";

//- Copy files and dicts
#include "copyFilesAndDictsCreateClosedManifoldMesh.H"



{
    Info << "--------------------------------" << endl;
    Info << tab << "Start '" << lastClosedManIMeshName << "' mesh generation" << nl << endl;

    //- Update mesh names according to local closed manifold
    word caseName = lastClosedManIMeshName;
    
    //- Run blockMesh
    #include "runBlockMesh.H"

    //- Run surfaceFeatures
    #include "runSurfaceFeatures.H"

    //- Run snappyHexMesh in parallel
    #include "runParSnappyHexMesh.H"
    
    Info << nl << tab << "Completed '" << lastClosedManIMeshName << "' mesh generation" << endl;
    Info << "--------------------------------" << endl;
    Info << tab << "Start '" << lastClosedManIMeshName << "' mesh manipulation" << nl << endl;
    
    //- Run renumberMesh
    #include "runRenumberMesh.H"
    
    if(changeDictCreatePatchTest)
    {
        //- Run changeDictionary
        #include "runChangeDictionary.H"
        
        //- Run createPatch
        #include "runCreatePatch.H"
    }
    
    //- Do we need to do topoSet? If yes, do it here!
    
    //- Write max duration of created closedManifold mesh
    #include "writeClosedManifoldMaxDuration.H"
    
    //- Write region region name of current closed manifold
    #include "writeClosedManifoldMeshRegion.H"
    
    Info << nl << tab << "Completed '" << lastClosedManIMeshName << "' mesh manipulation" << endl;
    Info << "--------------------------------" << endl;
}
   

