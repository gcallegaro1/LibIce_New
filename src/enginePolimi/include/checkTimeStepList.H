#ifdef _isEngineSolver
    scalar curTimeVal = runTime.theta();
    scalar curDeltaTimeVal = runTime.deltaTheta();
#else
    scalar curTimeVal = runTime.value();
    scalar curDeltaTimeVal = runTime.deltaTValue();
#endif

{
    scalar currWritingPrecision = IOstream::defaultPrecision();
    scalar tolExp = -1.0*currWritingPrecision;
    scalar adjustTimeStepTol = ::pow(10,tolExp);
    
    if (timeStepList)
    {
        forAll (timeStepValues, i)
        {
            /* OLD DEPRECATED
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
            */
            
            scalar timeToWrite = timeStepValues[i];
            
            //- Check if curTimeVal == timeToWrite
            if
            (
                curTimeVal > (timeToWrite-adjustTimeStepTol)
                &&
                curTimeVal < (timeToWrite+adjustTimeStepTol)
            )
            {
                Info<< "--> Saving fields at time: " 
                    << timeToWrite
                    << runTime.unit() << " <--"<< endl;
                
                runTime.writeNow();
                    
                break;
            }
        }
    }

    /* OLD DEPRECATED
    if
    (
        mag(runTime.value() - runTime.endTime().value())
        < 0.5*runTime.deltaTValue()
    )
    {
        runTime.writeNow();
    }
    */
    
    scalar endTimeInUserTime = runTime.timeToUserTime(runTime.endTime().value());
    
    //- Check if curTimeVal == endTimeInUserTime
    if
    (
        endTimeInUserTime > (curTimeVal-adjustTimeStepTol)
        &&
        endTimeInUserTime < (curTimeVal+adjustTimeStepTol)
    )
    {
        Info<< "--> Saving fields at end-time: " 
            << endTimeInUserTime
            << runTime.unit() << " <--"<< endl;
        runTime.writeNow();
    }
}

