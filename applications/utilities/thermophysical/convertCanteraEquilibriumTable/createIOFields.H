PtrList<scalarIOList> tableData(2*nSpecies+2);

label curTableDataLabel = 0;

fileName canteraArrayPath(canteraCaseDir/canteraTableName/canteraArrayDataDirName);

for(label ns = 0; ns < nSpecies; ns++)
{

    word eqFileName = "Y" + (speciesNames[ns]) + "Eq";

    IFstream eqFileStream(canteraArrayPath/eqFileName);

    tableData.set
    (
        curTableDataLabel,
        new scalarIOList
        (
            IOobject
            (
                eqFileName,
                runTime.constant(),
                runTime,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            readCanteraArray(eqFileStream, tableSize)
        )
    );

    curTableDataLabel++;

    word adfFileName = "Y" + (speciesNames[ns]) + "Adf";

    IFstream adfFileStream(canteraArrayPath/adfFileName);

    tableData.set
    (
        curTableDataLabel,
        new scalarIOList
        (
            IOobject
            (
                adfFileName,
                runTime.constant(),
                runTime,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            readCanteraArray(adfFileStream, tableSize)
        )
    );

    curTableDataLabel++;

}

word c0FileName = "c0";

IFstream c0FileStream(canteraArrayPath/c0FileName);

tableData.set
(
    curTableDataLabel,
    new scalarIOList
    (
        IOobject
        (
            c0FileName,
            runTime.constant(),
            runTime,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        readCanteraArray(c0FileStream, tableSize)
    )
);

curTableDataLabel++;

word cMaxFileName = "cMax";

IFstream cMaxFileStream(canteraArrayPath/cMaxFileName);

tableData.set
(
    curTableDataLabel,
    new scalarIOList
    (
        IOobject
        (
            cMaxFileName,
            runTime.constant(),
            runTime,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        readCanteraArray(cMaxFileStream, tableSize)
    )
);
