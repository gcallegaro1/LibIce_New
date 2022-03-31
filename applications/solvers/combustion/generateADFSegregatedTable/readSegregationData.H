/*IOdictionary tableGenDict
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
);*/


scalarField c2Interval(tableGenDict.lookup("c2Values"));
scalarField z2Interval(tableGenDict.lookup("z2ValuesPDF"));

Info << "z2Interval = " << z2Interval << endl;

scalar zMaxForRR(tableGenDict.lookupOrDefault("zMaxForRR", 1.0));

scalarField z2ValuesADF = tableProperties.lookup("z2Values");

label c2size = c2Interval.size();
label z2size = z2Interval.size();

label interpolationZSize(readLabel(tableGenDict.lookup("interpolationZSize")));
label interpolationCSize(readLabel(tableGenDict.lookup("interpolationCSize")));

labelList NPdfValuesForZ((tableGenDict.lookupOrDefault("NPdfForZ",labelList(z2Interval.size(), 20))));
labelList MPdfValuesForZ((tableGenDict.lookupOrDefault("MPdfForZ",labelList(z2Interval.size(), 200))));

labelList NPdfValuesForC((tableGenDict.lookupOrDefault("NPdfForC",labelList(c2Interval.size(), 20))));
labelList MPdfValuesForC((tableGenDict.lookupOrDefault("MPdfForC",labelList(c2Interval.size(), 200))));

if(NPdfValuesForC.size() != c2Interval.size())
{
    FatalErrorIn("generateSegregatedTable") << "Inconsistent size between c2Interval: " << c2Interval.size() << "and NPdfValuesForC " << NPdfValuesForC.size() << abort(FatalError);
}
if(MPdfValuesForC.size() != c2Interval.size())
{
    FatalErrorIn("generateSegregatedTable") << "Inconsistent size between c2Interval: " << c2Interval.size() << "and NPdfValuesForC " << MPdfValuesForC.size() << abort(FatalError);
}

if(NPdfValuesForZ.size() != z2Interval.size())
{
    FatalErrorIn("generateSegregatedTable") << "Inconsistent size between z2Interval: " << z2Interval.size() << " and NPdfValuesForZ " << NPdfValuesForZ.size() << abort(FatalError);
}
if(MPdfValuesForZ.size() != z2Interval.size())
{
    FatalErrorIn("generateSegregatedTable") << "Inconsistent size between z2Interval: " << z2Interval.size() << " and MPdfValuesForZ " << MPdfValuesForZ.size() << abort(FatalError);
}


//scalar epsilonPdf((tableGenDict.lookupOrDefault("epsilonPdf",1e-6)));

scalar epsilonPdf = 1e-12;

word PDFIntegrationMethod("constantPV");

if(tableGenDict.found("PDFIntegrationMethod"))
{
    PDFIntegrationMethod = word(tableGenDict.lookup("PDFIntegrationMethod"));
}

label nUniformPoints = 0;

if(PDFIntegrationMethod == "uniformGrid")
{
    nUniformPoints = readLabel(tableGenDict.lookup("nUniformPoints"));
}

scalar toleranceAtMaxVar = 1e-3;
if(tableGenDict.found("toleranceAtMaxVar"))
{
    toleranceAtMaxVar = readScalar(tableGenDict.lookup("toleranceAtMaxVar"));
}

PtrList<scalarIOList> segregatedTableData(5+nVirtualSpecies+nOutputSpecies);

Info << "z2size = " << z2size << endl;
Info << "c2size = " << c2size << endl;

Info << "Table size is : " << tableData.size() << ", will grow to " << tableData[0].size()/z2ValuesADF.size()*c2size*z2size << " because of segregation" << endl;

label segregatedTableSize = tableData[0].size()*c2size*z2size/z2ValuesADF.size();

label cDotIndex = -1;

label cMinIndex = -1;
label cMaxIndex = -1;

{

    label curLabel = 0;

    segregatedTableData.set
    (
        curLabel,
        new scalarIOList
        (
            IOobject
            (
                "segregatedcDot",
                runTime.constant(),
                runTime,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            scalarField(tableData[0].size()*c2size*z2size/z2ValuesADF.size(), 0)
        )
    );

    curLabel++;
    Info << "curLabel = " << curLabel << endl;

    segregatedTableData.set
    (
        curLabel,
        new scalarIOList
        (
            IOobject
            (
                "segregatedcMax",
                runTime.constant(),
                runTime,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            scalarField(tableData[0].size()*c2size*z2size/z2ValuesADF.size(), 0)
        )
    );

    curLabel++;
    Info << "curLabel = " << curLabel << endl;

    segregatedTableData.set
    (
        curLabel,
        new scalarIOList
        (
            IOobject
            (
                "segregatedcMin",
                runTime.constant(),
                runTime,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            scalarField(tableData[0].size()*c2size*z2size/z2ValuesADF.size(), 0)
        )
    );

    curLabel++;
    Info << "curLabel = " << curLabel << endl;

    segregatedTableData.set
    (
        curLabel,
        new scalarIOList
        (
            IOobject
            (
                "segregatedtableSh",
                runTime.constant(),
                runTime,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            scalarField(tableData[0].size()*c2size*z2size/z2ValuesADF.size(), 0)
        )
    );

    curLabel++;
    Info << "curLabel = " << curLabel << endl;

    scalar curEnd = curLabel + nVirtualSpecies;

    label localLabel = 0;

    for(label i = curLabel; i < curEnd; i++)
    {

        segregatedTableData.set
        (
            i,
            new scalarIOList
            (
                IOobject
                (
                    "segregatedvirtualSpecies"+Foam::name(localLabel),
                    runTime.constant(),
                    runTime,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                scalarField(tableData[0].size()*c2size*z2size/z2ValuesADF.size(), 0)
            )
        );

        localLabel++;

    }

    curLabel = curEnd;
    Info << "curLabel = " << curLabel << endl;
    curEnd = curLabel + nOutputSpecies;

    localLabel = 0;

    for(label i = curLabel; i < curEnd; i++)
    {

        segregatedTableData.set
        (
            i,
            new scalarIOList
            (
                IOobject
                (
                    "segregatedoutputSpecies"+outputSpeciesNames[localLabel],
                    runTime.constant(),
                    runTime,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                scalarField(tableData[0].size()*c2size*z2size/z2ValuesADF.size(), 0)
            )
        );

        localLabel++;

    }

    curLabel = curEnd;
    Info << "curLabel = " << curLabel << endl;

    segregatedTableData.set
    (
        curLabel,
        new scalarIOList
        (
            IOobject
            (
                "segregatedpvTime",
                runTime.constant(),
                runTime,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            scalarField(tableData[0].size()*c2size*z2size/z2ValuesADF.size(), 0)
        )
    );

    Info << "curLabel = " << curLabel << endl;

}

scalarIOList segregatedCOmegaDot
(
    IOobject
    (
        "segregatedCOmegaDot",
        runTime.constant(),
        runTime,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    scalarField(tableData[0].size()*c2size*z2size/z2ValuesADF.size(), 0)
);


forAll(tableData, i)
{

    if(tableData[i].name() == prefix+"ADFcDot")
    {
        cDotIndex = i;
    }

    if(tableData[i].name() == prefix+"ADFcMax")
    {
        cMaxIndex = i;
    }

    if(tableData[i].name() == prefix+"ADFcMin")
    {
        cMinIndex = i;
    }

}

label segregatedcDotIndex = -1;
forAll(segregatedTableData, i)
{
    if(segregatedTableData[i].name() == "segregatedcDot")
    {
        segregatedcDotIndex = i;
    }
}
