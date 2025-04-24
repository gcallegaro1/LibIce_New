// * * * Create dummy engineControlDict in case a standard case is processed * * * //

fileName dummyName("engineControlDict");
dictionary dummyEngineControlDict(dummyName);

//- Add al defualt entries requested by multiCycleEngineTime class
label dummyNCycles(1);
dummyEngineControlDict.add("nCycles", dummyNCycles, true);

scalarField dummyStartTimes(1,0);
dummyEngineControlDict.add("startTimes", dummyStartTimes, true);

scalarField dummyEndTimes(1,720);
dummyEngineControlDict.add("endTimes", dummyEndTimes, true);

scalarField dummyTimeSteps(1,0.1);
dummyEngineControlDict.add("deltaT", dummyTimeSteps, true);

scalarField dummyWriteIntervals(1,2);
dummyEngineControlDict.add("writeIntervals", dummyWriteIntervals, true);

scalar dummyStartTime(0);
dummyEngineControlDict.add("startTime", dummyStartTime, true);

word dummyCylOutZone("cylinderCells");
dummyEngineControlDict.add("cylinderOutputZone", dummyCylOutZone, true);

wordList dummyAvData(0);
dummyEngineControlDict.add("averageDataFields", dummyAvData, true);

wordList dummyFlowPatches(0);
dummyEngineControlDict.add("massFlowPatches", dummyFlowPatches, true);

scalar dummyThetaOut(0);
dummyEngineControlDict.add("thetaOutput", dummyThetaOut, true);
