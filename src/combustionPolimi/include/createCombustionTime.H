    Info<< "Create combustion time\n" << endl;

    Info << "args globalCaseName = " << args.globalCaseName() << endl;

    autoPtr<combustionTime> runTimePtr
    (
        combustionTime::New
        (
            Time::controlDictName,
            args.rootPath(),
            args.caseName(),
            args.globalCaseName()
        )
    );

    combustionTime& runTime = runTimePtr();
