    Info<< "Create engine time\n" << endl;

    Info << "args globalCaseName = " << args.globalCaseName() << endl;

    autoPtr<engineTime> runTimePtr
    (
        engineTime::New
        (
            Time::controlDictName,
            args.rootPath(),
            args.caseName(),
            args.globalCaseName()
        )
    );

    freePistonLinearGenerator& runTime = static_cast<freePistonLinearGenerator&>(runTimePtr());

    crankConRod& cCR = static_cast<crankConRod&>(runTimePtr());
    
    PIDController gasRebPID(runTime.engineDict(), "reboundPressure");
    PIDController compRatioPID(runTime.engineDict(), "compressionRatio");    
