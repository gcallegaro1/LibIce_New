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

  fileName controlFileName(casePath+"/system/chtControlDict");

  IFstream engineControlFile(controlFileName);

  dictionary CHTControlDict(engineControlFile);

  // Read switches
  const word coldFlowSolver(CHTControlDict.lookup("coldFlowSolver"));
  const word combustionSolver(CHTControlDict.lookup("combustionSolver"));
  const word chtSolver(CHTControlDict.lookup("chtSolver"));

  const word caseCFToCombustion(CHTControlDict.lookup("caseColdFlowToCombustion"));
  const scalar combustionStartTime(readScalar(CHTControlDict.lookup("combustionStartTime")));


  const label nCoresCombustion(readLabel(CHTControlDict.lookup("nCoresCombustion")));
  const label nCoresCHT(readLabel(CHTControlDict.lookup("nCoresCht")));
  const label nCoresReconstruction(readLabel(CHTControlDict.lookup("nCoresReconstruction")));


  const label startTime(readLabel(CHTControlDict.lookup("startTime")));
  const label endTime(readLabel(CHTControlDict.lookup("endTime")));

  const word startCase(CHTControlDict.lookup("startCase"));

  const wordList simulationList = {"coldFlow","combustion","cht"};
  const wordList solverList = {coldFlowSolver,combustionSolver,chtSolver};
  const labelList nCoresList = {1,nCoresCombustion,nCoresCHT};

  if(startCase != "coldFlow" && startCase != "combustion" && startCase != "cht")
  { 
    Info << "ERROR: StartCase " + startCase + " does not exist" << endl;
    return 1;
  }


