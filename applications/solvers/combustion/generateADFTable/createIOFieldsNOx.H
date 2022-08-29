
PtrList<scalarIOList> tableNOxData(0);

scalarField NOxValues(0);

Switch computeNOx = false;

if(tableGenDict.found("computeNOx"))
{
    computeNOx = Switch(tableGenDict.lookup("computeNOx"));
}
Info << "computeNOx: " << computeNOx << endl;
if(computeNOx)
{

    tableGenDict.lookup("NOxValues") >> NOxValues;
//     Info << "NOxValues: " << NOxValues << endl; 

    forAll(NOxValues, jj)
    {
        forAll(NOxValues, kk)
        {
            if(jj != kk)
            {
                if(NOxValues[jj] == NOxValues[kk])
                {
                    FatalErrorIn("") << "Duplicated NO Value variable value found, NO1 = " << interpolatedC[jj] << ", NO2 = " << interpolatedC[kk] << abort(FatalError);
                }
            }
        }
    }


    {

        label curLabel = 0;

        tableNOxData.setSize(curLabel + 1);

        tableNOxData.set
        (
            curLabel,
            new scalarIOList
            (
                IOobject
                (
                    "ADFNOxDotNO",
                    runTime.constant(),
                    runTime,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                scalarField(0)
            )
        );

        curLabel++;

        tableNOxData.setSize(curLabel + 1);

        tableNOxData.set
        (
            curLabel,
            new scalarIOList
            (
                IOobject
                (
                    "ADFNOxDotPV",
                    runTime.constant(),
                    runTime,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                scalarField(0)
            )
        );

        curLabel++;

        tableNOxData.setSize(curLabel + 1);

        tableNOxData.set
        (
            curLabel,
            new scalarIOList
            (
                IOobject
                (
                    "ADFNOxMax",
                    runTime.constant(),
                    runTime,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                scalarField(0)
            )
        );


        Info << "current index for NOx = " << curLabel << endl;

    }
    
}
label fieldIndexInTableNOx = 0;
