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


//- Set start and end cycles from engineControlDict dictionary
label iCycleStart = engineCycles.nCycleStartTime(); 
label iCycleEnd = engineCycles.nCycleEndTime();


//- Set start and end times inside each cycle from engineControlDict dictionary
scalar iCycleStartTime = engineCycles.cycleStartTime();;
scalar iCycleEndTime = engineCycles.cycleEndTime();
    
