{
    #ifdef _isEngineSolver
        scalar curTimeVal = runTime.theta();
        scalar curDeltaTimeVal = runTime.deltaTheta();
    #else
        scalar curTimeVal = runTime.value();
        scalar curDeltaTimeVal = runTime.deltaTValue();
    #endif

    scalar currWritingPrecision = IOstream::defaultPrecision();
    scalar tolExp = -1.0*currWritingPrecision;
    scalar adjustTimeStepTol = ::pow(10,tolExp);

    /* ONLY for debug    
    Info << nl << "curTimeVal = " << curTimeVal
         << nl << "curDeltaTimeVal = " << curDeltaTimeVal
         << nl << "nextTime = " << curTimeVal+curDeltaTimeVal
         << nl << "currWritingPrecision = " << currWritingPrecision
         << nl << "adjustTimeStepTol = " << adjustTimeStepTol
         << nl << "runTime.value() = " << runTime.value()
         << nl << "runTime.deltaTValue() = " << runTime.deltaTValue()
         << nl << "runTime.endTime().value() = " << runTime.endTime().value() << endl;
    */

    //- Restore previous deltaT, if modified
    if(adjustedTimeStepForWriteTime)
    {
        adjustedTimeStepForWriteTime = false;
        
        //- Restore previous deltaT only if time-step
        //  has not been yet updated 
        if
        (
            !(changedTimeStep)
            || 
            !(adjustTimeStep)
        )
        {
            runTime.setDeltaT(runTime.userTimeToTime(oldDeltaTimeVal));
            
            Info << nl << tab << tab << "WARNING: restored previous time step value " 
                                            << oldDeltaTimeVal << nl << endl;
        }
    }


    //- Update curDeltaTimeVal
    #ifdef _isEngineSolver
        curDeltaTimeVal = runTime.deltaTheta();
    #else
        curDeltaTimeVal = runTime.deltaTValue();
    #endif



    //- Check if adjust deltaT over timeStepList values
    if(timeStepList)
    {
        forAll(timeStepValues, timeI)
        {
            scalar timeToWrite = timeStepValues[timeI];
            
            //- Check only for first time that still needs to be written
            //  or are not going to be written at curTimeVal.
            //  Also check if the time has already been written, to
            //  avoid problems in case curTimeVal == timeToWrite, because
            //  just written.
            if
            (
                (timeToWrite > curTimeVal)
                &&
                (!timesAlreadyWritten[timeI])
            )
            {
                scalar nextTime = curTimeVal + curDeltaTimeVal;

                if(timeToWrite < (nextTime-adjustTimeStepTol))
                {
                    //Need to modify current time-step
                    
                    adjustedTimeStepForWriteTime = true;
                    timesAlreadyWritten[timeI] = true;
                    
                    oldDeltaTimeVal = curDeltaTimeVal;
                    
                    scalar adjustedDeltaT = timeToWrite - curTimeVal;  
                    adjustedDeltaT = max(adjustedDeltaT, min(adjustTimeStepTol, curDeltaTimeVal));
                                        
                    runTime.setDeltaT(runTime.userTimeToTime(adjustedDeltaT));
                    
                    Info << nl << tab << tab << "WARNING: adjusted time step from " 
                                            << oldDeltaTimeVal
                                            << " to " 
                                            << adjustedDeltaT
                                            << " for writing fields at time "
                                            << timeToWrite << nl << endl;
                }
                
                break;
            }
        }
    }


    //- Check if adjust deltaT for simulation endTime
    {
        scalar curTime = runTime.value();
        scalar curDelta = runTime.deltaTValue();
        
        scalar nextTime = curTime + curDelta;
        scalar nextNextTime = nextTime + curDelta;

        scalar nextTimeInUserTime = runTime.timeToUserTime(nextTime);
        scalar nextNextTimeInUserTime = runTime.timeToUserTime(nextNextTime);
        scalar endTimeInUserTime = runTime.timeToUserTime(runTime.endTime().value());

        if(endTimeInUserTime < (nextNextTimeInUserTime-adjustTimeStepTol))
        {   
            //- Check if nextTime == runTime.endTime().value()
            if
            (
                endTimeInUserTime > (nextTimeInUserTime-adjustTimeStepTol)
                &&
                endTimeInUserTime < (nextTimeInUserTime+adjustTimeStepTol)
            )
            {
                //- Do nothing, as nextTime is equal to endTime
                Info << "--> No need to adjust time-step as nextTime " 
                                        << nextTimeInUserTime
                                        << " is equal to simulation end-time "
                                        << endTimeInUserTime 
                                        << " <-- "<< endl;
            }
            else
            {
                //- Need to modify current time-step
                
                //- Update old delta-time in user time
                oldDeltaTimeVal = curDeltaTimeVal;
                
                scalar adjustedDeltaT = 0.0;   
                
                //- Check if from previous correction, the time-step has been changed.
                //  If yes, correct again the time-step.
                if(endTimeInUserTime < (nextTimeInUserTime-adjustTimeStepTol))
                {
                    adjustedDeltaT = endTimeInUserTime - curTimeVal;
                }
                else
                {
                    adjustedDeltaT = (endTimeInUserTime - curTimeVal)/2.0;
                }
                
                adjustedDeltaT = max(adjustedDeltaT, min(adjustTimeStepTol, curDeltaTimeVal));
                                     
                runTime.setDeltaT(runTime.userTimeToTime(adjustedDeltaT));
                
                Info << nl << tab << tab << "WARNING: adjusted time step from " 
                                        << oldDeltaTimeVal
                                        << " to " 
                                        << adjustedDeltaT
                                        << " for writing fields at simulation end-time "
                                        << endTimeInUserTime << nl << endl;
            }
        }
    }
}

