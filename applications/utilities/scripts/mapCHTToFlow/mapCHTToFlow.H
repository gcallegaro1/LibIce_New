  timeSelector::addOptions();
  argList::addBoolOption
  (
      "test",
      "displays only the commands but does not run them"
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

  Info<< "Reading setupEngineCHT dictionary\n" << endl;

  #include "createEngineTime.H"

  scalar latestTime = runTime.times().last().value();

  const word latestTimeName = Foam::name(latestTime);


  Info << "Latest CHT time: " << latestTime << endl;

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

  const bool piston(setupEngineCHTDict.lookupOrDefault("pistonCase", false));

  // Read solid regions name, flow cases
  wordList regionNames(setupEngineCHTDict.lookup("regionNamesCHTToFlow"));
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

  const string coldFlowCaseOld =casePath+"/../../cycle0" + Foam::name(cycleNumber) + "/coldFlow/";

  const string combustionCaseOld = casePath+"/../../cycle0" + Foam::name(cycleNumber) + "/combustion/";

  const string coldFlowCaseNew =casePath+"/../../cycle0" + Foam::name(cycleNumber + 1) + "/coldFlow/";

  const string combustionCaseNew = casePath+"/../../cycle0" + Foam::name(cycleNumber + 1) + "/combustion/";

  // write list of times of flow simulations
  string cmdTime = "foamListTimes -case " + coldFlowCaseOld + "/fullCycleCase > " + casePath + "timesColdFlow.txt";
  label i0 = runCommand(cmdTime,0);
  if(i0 != 0)
  {
      Info << "Error " << cmdTime << "aborted" << endl;
      return 1;
  }
  const scalarList timesListColdFlow = scalarListFromFile(casePath + "timesColdFlow.txt");

  const scalar coldFlow0Time = timesListColdFlow[0];

  Info << "First ColdFlow time " << coldFlow0Time << endl;

  const word coldFlowLastCase(setupEngineCHTDict.lookup("lastColdFlowCaseName"));

  const string targetCase = coldFlowCaseNew + "/" + "case0" + Foam::name(coldFlow0Time);
  const string coldFlowSourceCase = coldFlowCaseOld + "/" + coldFlowLastCase;


  cmdTime = "foamListTimes -latestTime -case " + casePath + " > " + casePath + "timesCHT.txt";
  label i1 = runCommand(cmdTime,0);

  if(i1 != 0)
  {
      Info << "Error " << cmdTime << "aborted" << endl;
      return 1;
  }

  scalarList timesListCHT = scalarListFromFile(casePath + "timesCHT.txt");
  
  Info << timesListCHT << endl;

  cmdTime = "foamListTimes -latestTime -case " + combustionCaseNew + " > " + casePath + "timesCombustionNew.txt";
  i1 = runCommand(cmdTime,0);

  if(i1 != 0)
  {
      Info << "Error " << cmdTime << "aborted" << endl;
      return 1;
  }

  scalarList timesListCombustionNew = scalarListFromFile(casePath + "timesCombustionNew.txt");
