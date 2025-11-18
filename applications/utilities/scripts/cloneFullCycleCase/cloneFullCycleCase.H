  timeSelector::addOptions();
  argList::addBoolOption
  (
      "test",
      "displays only the commands but does not run them"
  );

  argList::addOption
  (
      "sourceCase",
      "word",
      "source case"
  );
  argList::addOption
  (
      "targetCase",
      "word",
      "target case"
  );

  #include "setRootCase.H"
  const bool test = args.optionFound("test");

  const string sourceCase = args.rootPath() + "/"  + args.caseName() + "/" +  args["sourceCase"];
  Info << sourceCase << endl;
  const string targetCase = args.rootPath() + "/" + args.caseName() + "/" + args["targetCase"];

  fileName controlFileName(sourceCase+"/system/engineControlDict");

  IFstream engineControlFile(controlFileName);
  dictionary engineControlDict(engineControlFile);

  multiCycleEngineTime engineCycles
  (
      engineControlDict,
      Time::controlDictName,
      args.rootPath(),
      args.caseName() + "/" + args["sourceCase"]
  );

  scalarField casesTime = engineCycles.startTimes();

  wordList toCopy({"constant","system","init","dataTime","set*"});