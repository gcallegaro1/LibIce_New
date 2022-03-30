/*
dictionary postProcessingDict(tableGenDict.subDict("postProcessing"));
*/

wordList outputSpeciesNames
(
    tableProperties.lookup("outputSpecies")
);

label nOutputSpecies = outputSpeciesNames.size();

//fileName tablePath(fileName(tableGenDict.lookup("tablePath")).expand()); 

fileName tablePath(args.path());

PtrList<scalarIOList> tableData(5+nVirtualSpecies+nOutputSpecies); 

{

    label curLabel = 0;

    tableData.set
    (
        curLabel,
        new scalarIOList
        (
            IOobject
            (
                "cDot",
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
                "cMax",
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
                "cMin",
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
                "tableSh",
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
                    "virtualSpecies"+Foam::name(localLabel),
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
                    "outputSpecies"+outputSpeciesNames[localLabel],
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
                "pvTime",
                runTime.constant(),
                runTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );
       
}

label fieldIndexInTable = 0;
