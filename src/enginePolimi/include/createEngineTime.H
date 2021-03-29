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

    engineTime& runTime = runTimePtr();
