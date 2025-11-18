  timeSelector::addOptions();
  argList::addBoolOption
  (
      "test",
      "displays only the commands but does not run them"
  );
  argList::addBoolOption
  (
      "runAll",
      "run all the steps (thought for runCHT integration)"
  );

  argList::addBoolOption
  (
      "piston",
      "is a piston"
  );
  argList::addOption
  (
      "cycleNumber",
      "label",
      "current cycle number"
  );

  #include "setRootCase.H"
  const bool test = args.optionFound("test");

  const word casePath = args.rootPath()+"/"+args.caseName() + "/";

  #include "createEngineTime.H"

  IOdictionary engineGeometry
  (
      IOobject
      (
          "engineGeometry",
          runTime.constant(),
          runTime,
          IOobject::MUST_READ,
          IOobject::NO_WRITE,
          false
      )
  ); 
  
  fileName controlFileName(casePath+"/../../system/chtControlDict");

  IFstream engineControlFile(controlFileName);

  dictionary CHTControlDict(engineControlFile);

  scalar actualPosition0(readScalar(engineGeometry.lookup("pistonOZposition")));
  scalar CAD0(readScalar(engineGeometry.lookup("CADpistonOZposition")));
  scalar EVC(360 + (readScalar(CHTControlDict.lookup("combustionStartTime")) + 0.05));
  scalar piston0 = runTime.pistonPosition(CAD0);
  scalar pistonOffset = actualPosition0 + piston0;

  Info<< "Reading setupEngineCHT dictionary\n" << endl;

  IOdictionary setupEngineCHTDict
  (
    IOobject
    (
        "setupEngineCHTDict",
        runTime.system(),
        runTime,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
  );

  // Read switches
  bool postProcessWHF(setupEngineCHTDict.lookupOrDefault("postProcessWallHeatFlux", false));
  bool mapping(setupEngineCHTDict.lookupOrDefault("mapping", false));
  bool linerPostProcess(setupEngineCHTDict.lookupOrDefault("linerPostProcess", false));
  bool computationAverageHT(setupEngineCHTDict.lookupOrDefault("computationAverageHT", false));
  bool coldFlow(setupEngineCHTDict.lookupOrDefault("coldFlow", false));
  bool combustion(setupEngineCHTDict.lookupOrDefault("combustion", false));
  bool piston(setupEngineCHTDict.lookupOrDefault("pistonCase", false));
  bool mapOld(setupEngineCHTDict.lookupOrDefault("mapOldTemperature", false));

  if(args.optionFound("runAll"))
  {
    postProcessWHF = args.optionFound("runAll");
    mapping = args.optionFound("runAll");
    linerPostProcess = args.optionFound("runAll");
    computationAverageHT = args.optionFound("runAll");
    coldFlow = args.optionFound("runAll");
    combustion = args.optionFound("runAll");
    mapOld = args.optionFound("runAll");

  }

  if(args.optionFound("piston"))
  {
    piston = args.optionFound("piston");
  }


  Info << "postProcessWallHeatFlux: " << postProcessWHF << endl;
  Info << "Mapping: " << mapping << endl;
  Info << "linerPostProcess: " << linerPostProcess << endl;
  Info << "computationAverageHT: " << computationAverageHT << endl;
  Info << "coldFlow: " << coldFlow << endl;
  Info << "combustion: " << combustion << endl;
  Info << "pistonCase: " << piston << endl;
  Info << "map old temperature: " << mapOld << endl;

  // Read solid regions name, flow cases
  wordList regionNames(setupEngineCHTDict.lookup("regionNames"));
  if(piston)
  {
    regionNames = {"piston"};
  }

  label cycleNumber;

  if(args.optionFound("cycleNumber"))
  {
    cycleNumber = stoi(args["cycleNumber"]);
  }
  else
  {
    cycleNumber = readLabel(setupEngineCHTDict.lookup("cycleNumber"));
  }

  label cycleOld = cycleNumber - 1;

  const string coldFlowCase = args.rootPath()+"/../cycle0" + Foam::name(cycleNumber) + "/coldFlow/fullCycleCase";

  const string combustionCase = args.rootPath()+"/../cycle0" + Foam::name(cycleNumber) + "/combustion";

  const wordList linerRegionNames(setupEngineCHTDict.lookup("linerRegionNames"));

  string cmd;
  // write list of times of flow simulations
  cmd = "foamListTimes -case " + coldFlowCase + " > " + casePath + "timesColdFlow.txt";
  label i0 = runCommand(cmd,0);
  if(i0 != 0)
  {
      Info << "Error " << cmd << "aborted" << endl;
      return 1;
  }
  const scalarList timesListColdFlow = scalarListFromFile(casePath + "timesColdFlow.txt");

  // write list of times of flow simulations
  cmd = "foamListTimes -case " + coldFlowCase + " -time ':" + Foam::name(EVC) + "'" + " > " + casePath + "timesColdFlowEVC.txt";
  i0 = runCommand(cmd,0);
  if(i0 != 0)
  {
      Info << "Error " << cmd << "aborted" << endl;
      return 1;
  }
  scalarList timesListColdFlowEVC = scalarListFromFile(casePath + "timesColdFlowEVC.txt");

  cmd = "foamListTimes -case " + combustionCase + " > " + casePath + "timesCombustion.txt";
  label i1 = runCommand(cmd,0);

  if(i1 != 0)
  {
      Info << "Error " << cmd << "aborted" << endl;
      return 1;
  }

  scalarList timesListCombustion = scalarListFromFile(casePath + "timesCombustion.txt");

  fileName  outputFilePath(casePath + "timesCombustionShifted.txt");
  OFstream outFile(outputFilePath);
  forAll(timesListCombustion,time)
  {
    if(time > 0)
    {
        outFile << timesListCombustion[time] + 360 << endl;
    }
  }
  outFile.closed();

  cmd = "cat " + casePath + "timesColdFlowEVC.txt " + casePath + "timesCombustionShifted.txt > " + casePath + "timesInternal.txt";
  i1 = runCommand(cmd,0);
  if(i1 != 0)
  {
      Info << "Error " << cmd << "aborted" << endl;
      return 1;
  }

  const scalarList timesListInternal = scalarListFromFile(casePath + "timesInternal.txt");

  string oldCHTCase;
  scalarList timesListOldCHT;
  if(cycleNumber != 0)
  {
    oldCHTCase = args.rootPath()+"/../cycle0" + Foam::name(cycleOld) + "/" + args.caseName();
    cmd = "foamListTimes -latestTime -case " + oldCHTCase + " > " + casePath + "timesoldCHT.txt";
    i1 = runCommand(cmd,0);

    if(i1 != 0)
    {
        Info << "Error " << cmd << "aborted" << endl;
        return 1;
    }

    timesListOldCHT = scalarListFromFile(casePath + "timesoldCHT.txt");
  }

  // Read number of precessor to use in mapping (not possible for mapping on piston)
  label nProcessors(CHTControlDict.lookupOrDefault("nMappingProcessors",1));

  //Piston only works in single core
  if(piston)
  {
    nProcessors = 1;
  }

  const scalar coldFlow0Time = timesListColdFlow[0];

  Info << "First ColdFlow time " << coldFlow0Time << endl;
  
  const string firstColdFlowCase = coldFlowCase + "/../" + "case0" + Foam::name(coldFlow0Time);

