if(iTime < engineCycles.multiCycleEndTime())
{
    sTimes.append(iTime);
    Info << "\n sTimes : " << sTimes << endl;
    dynamicTimesDict.remove("startTimes");
    dynamicTimesDict.add("startTimes",sTimes);

    //      UList<scalar>::iterator iter = eTimes.end();
    eTimes.append(engineCycles.multiCycleEndTime());
    eTimes[eTimes.size()-2] = iTime;
    Info << "\n eTimes : " << eTimes << endl;
    dynamicTimesDict.remove("endTimes");
    dynamicTimesDict.add("endTimes",eTimes);

    dThetas.append(engineCycles.multiCycleDeltaT()[0]);
    Info << "\n dThetas : " << dThetas << endl;
    dynamicTimesDict.remove("deltaT");
    dynamicTimesDict.add("deltaT",dThetas);

    wIntervals.append(engineCycles.writeIntervals()[0]);
    Info << "\n wIntervals : " << wIntervals << endl;
    dynamicTimesDict.remove("writeIntervals");
    dynamicTimesDict.add("writeIntervals",wIntervals);
    dynamicTimesDict.regIOobject::write();
}
else
{
    Info << "startTimes, endTimes, deltaT and writeIntervals NOT updated because " << iTime 
    << " >=" << engineCycles.multiCycleEndTime() << endl;
}

cmd = "cp " + tempControlFileName + " " + controlFileName;
Info << "cmd: " << cmd << endl;
systemc(cmd);
