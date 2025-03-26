
{

    wordList topoSetDicts(0);

    fileName caseNamePath = fullGeometryCaseName;

    Time caseRunTime
    (
        Time::controlDictName,
        args.path(),
        caseNamePath
    );

    IOdictionary engineGeometry
    (
        IOobject
        (
            "engineGeometry",
            caseRunTime.constant(),
            caseRunTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );


    if(engineGeometry.subDict("meshParameters").found("topoSetDicts"))
    {
        topoSetDicts = wordList(engineGeometry.subDict("meshParameters").lookup("topoSetDicts"));
    }

    for(label id = 0; id < topoSetDicts.size(); id++)
    {
        word curDictionary = topoSetDicts[id];
        
        word runTopoSet = "topoSet -case " + fullGeometryCaseName + " -dict " + "system/" + curDictionary;
        
        runCommand(runTopoSet, test);
          
    }
    
}    
