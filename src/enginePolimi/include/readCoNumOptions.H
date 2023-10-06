label curTimeLabel = -1;
label curTimeLabelOld = curTimeLabel;

bool changedTimeStep = false;

Switch variableCourantNumber = false;

if(runTime.controlDict().found("variableCourantNumber"))
{
    variableCourantNumber = Switch(runTime.controlDict().lookup("variableCourantNumber"));
}

scalarField startTimes;
scalarField CoNums;
scalarField maxDeltaTValues;


if(variableCourantNumber)
{

    startTimes =
    scalarField 
    (
        runTime.controlDict().lookup("startTimes")
    );

    CoNums =
    scalarField
    (
        runTime.controlDict().lookup("CoNums")
    );

    maxDeltaTValues =
    scalarField
    (
        runTime.controlDict().lookup("maxDeltaTValues")
    );

}

label size1 = startTimes.size(); 
label size2 = CoNums.size(); 
label size3 = maxDeltaTValues.size(); 

if(! ( (size1 == size2) && (size2 == size3) ))
{
    FatalErrorIn("") << nl 
            << "Entries startTimes and CoNums must have the same size" << nl
            << "startTime size = " << startTimes.size() << nl
            << "CoNums size = " << CoNums.size()   << nl
            << "maxDeltaTValues size = " << maxDeltaTValues.size()   << nl
            << abort(FatalError); 
}
