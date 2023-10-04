    IOdictionary tableGenDict
    (
        IOobject
        (
            "chemistryTableProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    fileName canteraCaseDir(fileName(tableGenDict.lookup("canteraCaseDir")).expand());
    word canteraTableName(tableGenDict.lookup("canteraTableName"));

    word canteraArrayDataDirName(tableGenDict.lookup("canteraArrayDataDirName"));
    word canteraTablePropertiesName(tableGenDict.lookup("canteraTablePropertiesName"));

    fileName canteraLibraryPath(canteraCaseDir/canteraTableName);
    IFstream canteraSettingsName(canteraLibraryPath/canteraTablePropertiesName);

    dictionary canteraTableProperties(canteraSettingsName);

    scalarField eqvInterval(0);
    scalarField tInterval(0);
    scalarField pInterval(0);
    scalarField egrInterval(0);

    {
        eqvInterval = scalarField(canteraTableProperties.lookup("eqvrValues"));
        tInterval = scalarField(canteraTableProperties.lookup("TValues"));
        pInterval = scalarField(canteraTableProperties.lookup("pValues"));
        egrInterval = scalarField(canteraTableProperties.lookup("EGRValues"));
    }


    label tableSize = 1;
    if(eqvInterval.size())
    {
        tableSize *= eqvInterval.size();
    }
    if(tInterval.size())
    {
        tableSize *= tInterval.size();
    }
    if(pInterval.size())
    {
        tableSize *= pInterval.size();
    }
    if(egrInterval.size())
    {
        tableSize *= egrInterval.size();
    }

    Info << "table size is " << tableSize << endl;
