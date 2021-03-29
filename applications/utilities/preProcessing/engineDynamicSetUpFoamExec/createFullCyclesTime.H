Info << args.rootPath() << endl;

fileName controlFileName(args.rootPath()+"/"+args.caseName()+"/system/engineControlDict");

IFstream engineControlFile(controlFileName);

dictionary engineControlDict(engineControlFile);

multiCycleEngineTime engineCycles
(
    engineControlDict,
    Time::controlDictName,
    args.rootPath(),
    args.caseName()
);

fileName tempControlFileName(args.rootPath()+"/"+args.caseName()+"/system/engineControlDict_temp");

string cmd = "cp " + controlFileName + " " + tempControlFileName;
systemc(cmd);

IOdictionary dynamicTimesDict
(
    IOobject
    (
        "engineControlDict_temp",
        engineCycles.time().system(),
        engineCycles.db(),
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    )
);

scalarList sTimes = engineCycles.startTimes();
scalarList eTimes = engineCycles.endTimes();
scalarList dThetas = engineCycles.multiCycleDeltaT();
scalarList wIntervals = engineCycles.writeIntervals();

// init file for the first .stl creation
std::fstream moveFile;
moveFile.open ("moveOutput.txt",std::fstream::out | std::fstream::trunc);
scalar initialTime = engineCycles.multiCycleStartTime();
moveFile << initialTime <<" " << "\n" ;
moveFile.close();
