
    Info << args.rootPath() << endl;

    fileName controlFileName(args.rootPath()+"/"+args.caseName()+"/system/engineControlDict");

    IFstream engineControlFile(controlFileName);

    dictionary engineControlDict(engineControlFile);

    multiCycleEngineTime engineCycles
    (
        engineControlDict,
        Time::controlDictName,
        args.rootPath(),
        args.caseName()
    );

