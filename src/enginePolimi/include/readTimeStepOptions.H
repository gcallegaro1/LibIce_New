Switch multipleTimeSteps = false;

if(runTime.controlDict().found("multipleTimeSteps"))
{
    multipleTimeSteps = Switch(runTime.controlDict().lookup("multipleTimeSteps"));
}

scalarField startTimes;
scalarField timeSteps;
scalarField writeIntervals;

if(multipleTimeSteps)
{

    startTimes =
    scalarField 
    (
        runTime.controlDict().lookup("startTimes")
    );

    timeSteps =
    scalarField
    (
        runTime.controlDict().lookup("timeSteps")
    );

    writeIntervals =
    scalarField
    (
        runTime.controlDict().lookup("writeIntervals")
    );

}

label size1 = startTimes.size(); 
label size2 = timeSteps.size(); 
label size3 = writeIntervals.size(); 

if(! ( (size1 == size2) && (size2 == size3) ))
{
    FatalErrorIn("") << nl 
            << "Entries startTimes, timeSteps and writeIntervals must have the same size" << nl
            << "startTime size = " << startTimes.size() << nl
            << "timeSteps size = " << timeSteps.size()   << nl
            << "writeIntervals size = " << writeIntervals.size()  << endl
            << abort(FatalError); 
}
