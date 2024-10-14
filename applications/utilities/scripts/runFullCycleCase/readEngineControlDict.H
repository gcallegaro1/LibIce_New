// ****** READ "system/engineControlDict" and create multiCycleEngineTimeEvo

//- Read engineControlDict dictionary
fileName controlFileName(args.rootPath()+"/"+args.caseName()+"/system/engineControlDict");
IFstream engineControlFile(controlFileName);

dictionary engineControlDict(engineControlFile);


//- Create multiCycleEngineTimeEvo
multiCycleEngineTimeEvo engineCycles
(
    engineControlDict,
    Time::controlDictName,
    args.rootPath(),
    args.caseName()
);


// * * Define options for "exceptional" simulation startTimes * * //

//- startTime inside mesh 
//  (e.g. restart a previously interrupted simulation in the middle of a mesh-case).
//  In this case, ONLY 1 case should be detected.
//  This is a variable which will be modified ONLY when this case will be detected!
bool foundFirstCaseWithTimeInMesh = false;
    
