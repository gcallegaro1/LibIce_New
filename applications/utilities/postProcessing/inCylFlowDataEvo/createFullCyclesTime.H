
    Info << args.rootPath() << endl;

    #include "createDummyEngineControlDict.H" 
    
    dictionary engineControlDict(dummyName);
    
    //fileName controlFileName(args.rootPath()+"/"+args.caseName()+"/system/engineControlDict");
    //fileName controlFileName(args.rootPath()+"/system/engineControlDict");
    fileName controlFileName(args.rootPath()+"/"+args.globalCaseName()+"/system/engineControlDict");
    
    if (exists(controlFileName))
    {
        IFstream engineControlFile(controlFileName);
        dictionary engineControlDictFullCycle(engineControlFile);
 
        engineControlDict = engineControlDictFullCycle;
        
        Info << "--> Full-cycle case detected! -> Read engineControlDict at path: " << controlFileName << endl;
    }
    else
    {
        engineControlDict = dummyEngineControlDict;
        
        Info << "--> Initialize dummy engineControlDict" << endl;
    }   
    

    multiCycleEngineTime engineCycles
    (
        engineControlDict,
        Time::controlDictName,
        args.rootPath(),
        args.caseName()
    );

