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

    scalarField zInterval(0);
    scalarField tInterval(0);
    scalarField pInterval(0);
    scalarField cInterval(0);
    scalarField c2Interval(0);
    scalarField z2Interval(0);
    scalarField ChiInterval(0);

    scalar stoichiometricMixtureFraction(readScalar(canteraTableProperties.lookup("stoichiometricMixtureFraction")));



    {
        zInterval = scalarField(canteraTableProperties.lookup("zValues"));
        tInterval = scalarField(canteraTableProperties.lookup("tValues"));
        pInterval = scalarField(canteraTableProperties.lookup("pValues"));
        cInterval = scalarField(canteraTableProperties.lookup("cValues"));
    }

    if(canteraTableProperties.found("z2Values"))
    {
        z2Interval = scalarField(canteraTableProperties.lookup("z2Values"));
    }
    if(canteraTableProperties.found("c2Values"))
    {
        c2Interval =  scalarField(canteraTableProperties.lookup("c2Values"));
    }
    if(canteraTableProperties.found("ChiValues"))
    {
        ChiInterval =  scalarField(canteraTableProperties.lookup("ChiValues"));
    }

    Switch assumeMixingLine(canteraTableProperties.lookup("assumeMixingLine"));
    Switch includeFuelEvaporation(canteraTableProperties.lookup("includeFuelEvaporation"));
    scalar TFuelMixingLine = 300;
    if(assumeMixingLine)
    {
        TFuelMixingLine = readScalar(canteraTableProperties.lookup("TFuelMixingLine"));
    }

    wordList speciesNames(canteraTableProperties.lookup("species"));
    label nSpecies = speciesNames.size();
    scalarField speciesW(canteraTableProperties.lookup("speciesW"));

    label tableSize = 1;
    if(zInterval.size())
    {
        tableSize *= zInterval.size();
    }
    if(cInterval.size())
    {
        tableSize *= cInterval.size();
    }
    if(tInterval.size())
    {
        tableSize *= tInterval.size();
    }
    if(pInterval.size())
    {
        tableSize *= pInterval.size();
    }
    if(z2Interval.size())
    {
        tableSize *= z2Interval.size();
    }
    if(ChiInterval.size())
    {
        tableSize *= ChiInterval.size();
    }
    if(c2Interval.size())
    {
        tableSize *= c2Interval.size();
    }

    Info << "table size is " << tableSize << endl;



