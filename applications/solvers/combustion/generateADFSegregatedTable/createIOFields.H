/*
dictionary postProcessingDict(tableGenDict.subDict("postProcessing"));
*/

word prefix = "";

Switch useRepairedFields(tableGenDict.lookup("useRepairedFields"));

if(useRepairedFields)
{
    prefix = "repaired";
}

wordList outputSpeciesNames
(
    tableProperties.lookup("outputSpecies")
);

label nOutputSpecies = outputSpeciesNames.size();

//fileName tablePath(fileName(tableGenDict.lookup("tablePath")).expand());

fileName tablePath(args.path());

PtrList<scalarIOList> tableData(5+nVirtualSpecies+nOutputSpecies);

{
    
    label cMaxIndex = -1;
    label cMinIndex = -1;

    Info << "field = " << prefix+"ADFcDot" << endl;

    label curLabel = 0;

    tableData.set
    (
        curLabel,
        new scalarIOList
        (
            IOobject
            (
                prefix+"ADFcDot",
                runTime.constant(),
                runTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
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
                prefix+"ADFcMax",
                runTime.constant(),
                runTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );
    cMaxIndex = curLabel;

    curLabel++;

    tableData.set
    (
        curLabel,
        new scalarIOList
        (
            IOobject
            (
                prefix+"ADFcMin",
                runTime.constant(),
                runTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );
    cMinIndex = curLabel;

    /*
    forAll(tableData[0], ti)
    {
        tableData[0][ti] /= max(SMALL, tableData[cMaxIndex][ti]-tableData[cMinIndex][ti]);
    }   
    */
    
    curLabel++;

    tableData.set
    (
        curLabel,
        new scalarIOList
        (
            IOobject
            (   
            
                prefix+"ADFtableSh",
                runTime.constant(),
                runTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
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
                    prefix+"ADFvirtualSpecies"+Foam::name(localLabel),
                    runTime.constant(),
                    runTime,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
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
                    prefix+"ADFoutputSpecies"+outputSpeciesNames[localLabel],
                    runTime.constant(),
                    runTime,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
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
                prefix+"ADFpvTime",
                runTime.constant(),
                runTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );

}

label fieldIndexInTable = 0;
