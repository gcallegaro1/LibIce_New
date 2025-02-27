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
        
        //- Order from min to max the timeStepValues list
        //  removing equal times
        DynamicList<scalar> orderedTimeList(0);
        scalar prevAllocatedTime = -GREAT;
        label timesToAllocate = timeStepValues.size();
        
        while(timesToAllocate > 0)
        {
            bool foundTime = false;
            scalar minTimeFound = GREAT;
            
            forAll(timeStepValues, valI)
            {
                scalar timeI = timeStepValues[valI];
                
                if
                (
                    (timeI > prevAllocatedTime)
                    &&
                    (timeI < minTimeFound)
                )
                {
                    foundTime = true;
                    minTimeFound = timeI;
                }
            }
            
            //- Skip allocation if found an already allocated time
            //  (case of equal times inserted in list)
            if(foundTime)
            {
                orderedTimeList.append(minTimeFound);           
                prevAllocatedTime = minTimeFound;
            }
                     
            timesToAllocate = timesToAllocate-1;
        }
        
        timeStepValues = scalarField(orderedTimeList);
        Info << "Ordered list of timeStepValues: " << timeStepValues << endl;
    }
    
    //- Keep memory of previous deltaT in case 
    //  of adjust time-step for writing time.
    bool adjustedTimeStepForWriteTime = false;
    
    scalar oldDeltaTimeVal = 0.0;
    
    //- Define a boolList to keep memory of
    //  times to write for which the time-step
    //  has already been modified, hence results
    //  already written.
    List<bool> timesAlreadyWritten(timeStepValues.size(), false);

