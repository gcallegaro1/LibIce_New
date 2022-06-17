
    Info<< "Create mesh\n" << endl;

    Foam::word regionName;

    if (args.optionReadIfPresent("region", regionName))
    {
        Foam::Info
            << "Create mesh " << regionName << " for time = "
            << runTime.timeName() << Foam::nl << Foam::endl;
    }
    else
    {
        regionName = Foam::fvMesh::defaultRegion;
        Foam::Info
            << "Create mesh for time = "
            << runTime.timeName() << Foam::nl << Foam::endl;
    }



    autoPtr<splitCycleEngineTopoChangerMesh> meshPtr
    (
        splitCycleEngineTopoChangerMesh::New
        (
            IOobject
            (
                regionName,
                runTime.timeName(),
                runTime,
                IOobject::MUST_READ
            )
        )
    );

    splitCycleEngineTopoChangerMesh& mesh = meshPtr();

    Switch checkEngineMesh =
    (
        runTime.engineDict().lookup("checkMesh")
    );
                          
                          
                          
                          
