    Switch timeStepList(false);

    if(runTime.controlDict().found("timeStepList"))
    {
        timeStepList = Switch(runTime.controlDict().lookup("timeStepList"));
    }

    scalarField timeStepValues(0);

    if(timeStepList)
    {
        timeStepValues = scalarField(runTime.controlDict().lookup("timeStepValues"));
        Info << "timeStepValues: " << timeStepValues << endl;
    }

