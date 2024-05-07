if(createACMIBaffles)
{

    word createBafflesDictName(meshParametersDict.lookupOrDefault("createBafflesDictNameACMI", word("createBafflesDict")));
    word topoSetDictName(meshParametersDict.lookupOrDefault("topoSetDictNameACMI", word("topoSetDict")));

    string cmd1 = "topoSet -case " ;
    cmd1 += fullGeometryCaseName;
    cmd1 += " -dict system/";
    cmd1 += topoSetDictName;
    runCommand(cmd1, false);

    string cmd2 = "createBaffles -case " ;
    cmd2 += fullGeometryCaseName;
    cmd2 += " -dict system/";
    cmd2 += createBafflesDictName;
    cmd2 += " -overwrite";
    runCommand(cmd2, false);


}