if(startTimes.size() == 1)
{
    curTimeLabel = 0; 
}
else
{
    for(label i = 0; i < startTimes.size() - 1; i++)
    {    
        if(runTime.theta() >= startTimes[i]  && runTime.theta() < (startTimes[i+1]))
        {
            curTimeLabel = i;
        }  
      
        if(mag(runTime.theta() - startTimes[i]) < 1e-10)
        {
            curTimeLabel = i;
        }
    
        if(mag(runTime.theta() - startTimes[i+1]) < 1e-10)
        {
            curTimeLabel = i+1;
        }
        
    }

    if(runTime.theta() >= startTimes[startTimes.size() - 1])
    {
        curTimeLabel = startTimes.size() - 1;
    }


}

if(curTimeLabel != curTimeLabelOld)
{
    
    
    changedTimeStep = true;
//    runTime.setControls();

    
    runTime.setStartTime
    (
        runTime.userTimeToTime(startTimes[curTimeLabel])
    );

    runTime.setDeltaT(runTime.userTimeToTime(timeSteps[curTimeLabel]));
    //runTime.setWriteInterval(runTime.userTimeToTime(writeIntervals[curTimeLabel]));
//    runTime.setWriteInterval((writeIntervals[curTimeLabel]));
    
}
else
{
    changedTimeStep = false;
}


if(firstTimeStep)
{
    firstTimeStep = false;
    runTime.setWriteInterval(runTime.userTimeToTime(writeIntervals[curTimeLabel]), 0);
}
else
{  
    firstTimeStep = false;
    if(changedTimeStep)
    {
        runTime.setWriteInterval(runTime.userTimeToTime(writeIntervals[curTimeLabel]), 0);
    }
}


//runTime.setWriteInterval((writeIntervals[curTimeLabel]));

//Info << "time step = " << timeSteps[curTimeLabel] << endl;
//Info << "write interval = " << writeIntervals[curTimeLabel] << endl;


