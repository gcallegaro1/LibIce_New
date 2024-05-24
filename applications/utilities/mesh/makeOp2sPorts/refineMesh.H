if(refineMesh)
{

    word refineMeshDictName(meshParametersDict.lookupOrDefault("refineMeshDictName", word("refineMeshDict")));
    word topoSetDictName(meshParametersDict.lookupOrDefault("topoSetDictNameForRefinement", word("topoSetDict")));

    string cmd1 = "topoSet -case " ;
    cmd1 += fullGeometryCaseName;
    cmd1 += " -dict system/";
    cmd1 += topoSetDictName;
    runCommand(cmd1, false);

    string cmd2 = "refineMesh -case " ;
    cmd2 += fullGeometryCaseName;
    cmd2 += " -dict system/";
    cmd2 += refineMeshDictName;
    cmd2 += " -overwrite";
    runCommand(cmd2, false);


}
