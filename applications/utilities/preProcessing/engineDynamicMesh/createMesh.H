// * * Create engine dynamic mesh

Info<< "--------------------------------" << endl;
Info<< tab << "Start engine dynamic mesh generation for '" << dynamicMeshApproachName[currDynamicMesh] << "'" << nl << endl;

switch(currDynamicMesh)
{
    case FvMOTION:
        #include "createMeshFvMotionEngineMesh.H"
        break;
    case LAYERING:
        //TO BE IMPLEMENTED
        break;
    case SIMPLEPISTON:
        #include "createMeshSimplePistonEngineMesh.H"
        break;
    default:
        FatalErrorIn("engineDynamicMesh.C") << endl
            << "Not available dynamicMesh approach!" << endl
            << "Please specify one of the following approaches inside 'constant/engineGeometry' dictionary:" << endl
            << "    'fvMotionEngineMesh' --> mesh deformation" << endl
            << "    'pistonLayer' --> layer addition/removal" << endl
            << exit(FatalError);
}

//- Merge the dynamic mesh with the last portsMesh
if(ports)
{
    #include "runMergeMeshesWithPorts.H"
}

//- Create the test mesh of wedge type
if(wedgeMesh)
{
    #include "createWedgeMesh.H"
}

Info<< nl << tab << "Completed engine dynamic mesh generation for '" << dynamicMeshApproachName[currDynamicMesh] << "'" << endl;
Info<< "--------------------------------" << endl;
Info<< tab << "Start engine dynamic mesh manipulation for '" << dynamicMeshApproachName[currDynamicMesh] << "'" << nl << endl;

//- Run renumberMesh
#include "runRenumberMesh.H"

if(changeDictCreatePatchTest)
{
    //- Run changeDictionary
    #include "runChangeDictionary.H"

    //- Run createPatch
    #include "runCreatePatch.H"
}

//- Run topoSet
if(topoSetTest)
{
    #include "runTopoSet.H"
}

//- Create the baffles for ports coupling
if(createBafflesBeforeMeshMotion && createBafflesTest)
{
    #include "checkCreateBaffles.H"
}

//- Write region names that are now meshed together
//  but which could be also handled separately.
#include "writeDynamicMeshRegions.H"

Info<< nl << tab << "Completed engine dynamic mesh manipulation for '" << dynamicMeshApproachName[currDynamicMesh] << "'" << endl;
