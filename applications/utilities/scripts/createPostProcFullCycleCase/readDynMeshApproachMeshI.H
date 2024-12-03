// **** Which dynamic mesh approach was used?

fileName dynMeshSubDictFileName(args.rootPath()+"/"+args.caseName()+"/constant/engineGeometry");
word dynMeshSubDict = "engineTopoChangerMeshType";

word userDefDynamicMeshApproach = engineCycles.readDynamicMeshApproachForMeshI
                                    (
                                        dynMeshSubDictFileName,
                                        dynMeshSubDict,
                                        meshStartTime,
                                        "case",
                                        debug
                                    );


if(userDefDynamicMeshApproach == "fvMotionEngineMesh")
{
    currDynamicMesh = FvMOTION;
}
else if(userDefDynamicMeshApproach == "pistonLayer")
{
    currDynamicMesh = LAYERING;
}
else
{
    FatalErrorIn("createPostProcFullCycleCase.C/readDynMeshApproachMeshI.H") << endl
        << "Not available dynamicMesh approach!" << endl
        << "Please specify one of the following approaches inside 'constant/engineGeometry' dictionary:" << endl
        << tab << "'fvMotionEngineMesh' --> mesh deformation" << endl
        << tab << "'pistonLayer' --> layer addition/removal" << endl
        << exit(FatalError);
}

