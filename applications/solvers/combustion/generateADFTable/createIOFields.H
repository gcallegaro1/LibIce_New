// dictionary postProcessingDict(tableGenDict.subDict("postProcessing"));

wordList outputSpeciesNames
(
    fLibrary->outputSpecies()
//    postProcessingDict.lookup("outputSpecies")
);

label nOutputSpecies = outputSpeciesNames.size();

fileName masterDir(fileName(tableGenDict.lookup("masterDir")).expand());
word ADFTableName(tableGenDict.lookup("ADFTableName"));
word PSRTableName(tableGenDict.lookup("tableName"));

if(ADFTableName == PSRTableName)
{
    FatalErrorIn(args.executable()) << "tableName and ADFTableName cannot have the same name. Please change the ADFTableName entry." << endl;
}

//fileName tablePath(fileName(masterDir/ADFTableName));
//mkDir(tablePath);

fileName tablePath(args.path());

PtrList<scalarIOList> tableData(6+nVirtualSpecies+nOutputSpecies+1);

{

    label curLabel = 0;

    tableData.set
    (
        curLabel,
        new scalarIOList
        (
            IOobject
            (
                "ADFcDot",
                runTime.constant(),
                runTime,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            scalarField(0)
        )
    );

    curLabel++;

    tableData.set
    (
        curLabel,
        new scalarIOList
        (
            IOobject
            (
                "ADFcMax",
                runTime.constant(),
                runTime,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            scalarField(0)
        )
    );

    curLabel++;

    tableData.set
    (
        curLabel,
        new scalarIOList
        (
            IOobject
            (
                "ADFcMin",
                runTime.constant(),
                runTime,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            scalarField(0)
        )
    );

    curLabel++;

    tableData.set
    (
        curLabel,
        new scalarIOList
        (
            IOobject
            (
                "ADFtauDly",
                runTime.constant(),
                runTime,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            scalarField(0)
        )

    );

    curLabel++;

    tableData.set
    (
        curLabel,
        new scalarIOList
        (
            IOobject
            (
                "ADFITau",
                runTime.constant(),
                runTime,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            scalarField(0)
        )

    );

    curLabel++;

    tableData.set
    (
        curLabel,
        new scalarIOList
        (
            IOobject
            (
                "ADFtableSh",
                runTime.constant(),
                runTime,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            scalarField(0)
        )
    );

    curLabel++;

    scalar curEnd = curLabel + nVirtualSpecies;

    label localLabel = 0;

    for(label i = curLabel; i < curEnd; i++)
    {

        tableData.set
        (
            i,
            new scalarIOList
            (
                IOobject
                (
                    "ADFvirtualSpecies"+Foam::name(localLabel),
                    runTime.constant(),
                    runTime,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                scalarField(0)
            )
        );

        localLabel++;

    }

    curLabel = curEnd;
    curEnd = curLabel + nOutputSpecies;

    localLabel = 0;

    for(label i = curLabel; i < curEnd; i++)
    {

        tableData.set
        (
            i,
            new scalarIOList
            (
                IOobject
                (
                    "ADFoutputSpecies"+outputSpeciesNames[localLabel],
                    runTime.constant(),
                    runTime,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                scalarField(0)
            )
        );

        localLabel++;

    }

    curLabel = curEnd;

    tableData.set
    (
        curLabel,
        new scalarIOList
        (
            IOobject
            (
                "ADFpvTime",
                runTime.constant(),
                runTime,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            scalarField(0)
        )
    );


}

label fieldIndexInTable = 0;
