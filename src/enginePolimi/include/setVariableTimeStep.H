#ifdef _isEngineSolver
    scalar curTimeVal = runTime.theta();
#else
    scalar curTimeVal = runTime.value();
#endif


if(startTimes.size() == 1)
{
    curTimeLabel = 0; 
}
else
{
    for(label i = 0; i < startTimes.size() - 1; i++)
    {    
        if(curTimeVal >= startTimes[i]  && curTimeVal < (startTimes[i+1]))
        {
            curTimeLabel = i;
        }  
      
        if(mag(curTimeVal - startTimes[i]) < 1e-10)
        {
            curTimeLabel = i;
        }
    
        if(mag(curTimeVal - startTimes[i+1]) < 1e-10)
        {
            curTimeLabel = i+1;
        }
        
    }

    if(curTimeVal >= startTimes[startTimes.size() - 1])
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
    runTime.setWriteInterval(runTime.userTimeToTime(writeIntervals[curTimeLabel]), 0);
}
else
{
    if(changedTimeStep)
    {
        runTime.setWriteInterval(runTime.userTimeToTime(writeIntervals[curTimeLabel]), 0);
    }
}


//runTime.setWriteInterval((writeIntervals[curTimeLabel]));

//Info << "time step = " << timeSteps[curTimeLabel] << endl;
//Info << "write interval = " << writeIntervals[curTimeLabel] << endl;


