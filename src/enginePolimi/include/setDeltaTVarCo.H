
#ifdef _isEngineSolver
    scalar curTimeVal = runTime.theta();
#else
    scalar curTimeVal = runTime.value();
#endif

curTimeLabelOld = curTimeLabel;

if(startTimes.size() == 1)
{
    curTimeLabel = 0; 
}
else
{
    
    for(label i = 0; i < startTimes.size() -1; i++)
    {
        if(curTimeVal >= startTimes[i])
        {
            curTimeLabel = i;
        }  
    }
    
    /*    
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
    */

}

if(curTimeLabel != curTimeLabelOld)
{

    changedTimeStep = true;
    maxCo = CoNums[curTimeLabel];
    maxDeltaT = maxDeltaTValues[curTimeLabel];
    
    Info << "Setting maximum Courant Number to " << maxCo << endl;
    Info << "Setting maximum delta T to " << maxDeltaT << endl;    
      
}
else
{
    changedTimeStep = false;
}

if (adjustTimeStep)
{
    
    Info << "curTimeLabel = " << curTimeLabel << endl;

    maxCo = CoNums[curTimeLabel];
    maxDeltaT = maxDeltaTValues[curTimeLabel];
    
    Info << "Maximum Courant Number is : " << maxCo << endl;

    scalar maxDeltaTFact = maxCo/(CoNum + small);
    scalar deltaTFact = min(min(maxDeltaTFact, 1.0 + 0.1*maxDeltaTFact), 1.2);

    runTime.setDeltaT
    (
        min
        (
            deltaTFact*runTime.deltaTValue(),
            maxDeltaT
        )
    );

    Info<< "deltaT = " <<  runTime.deltaTValue() << endl;
}

// ************************************************************************* //
