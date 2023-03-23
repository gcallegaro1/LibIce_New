#ifdef _isEngineSolver
    scalar curTimeVal = runTime.theta();
    scalar curDeltaTimeVal = runTime.deltaTheta();
#else
    scalar curTimeVal = runTime.value();
    scalar curDeltaTimeVal = runTime.deltaTValue();
#endif

if (timeStepList)
{
    forAll (timeStepValues, i)
    {
        if
        (
            mag(timeStepValues[i] - curTimeVal)
          < 0.5*curDeltaTimeVal                                 \
        )
        {
            Info<< "Saving timestep " << timeStepValues[i]
                << runTime.unit() << endl;
            
            runTime.writeNow();
            
            Info<< "For time step value " << timeStepValues[i]
                << " we should have saved" << endl;
                
            break;
        }
    }
}

if
(
    mag(runTime.value() - runTime.endTime().value())
    < 0.5*runTime.deltaTValue()
)
{
    runTime.writeNow();
}

