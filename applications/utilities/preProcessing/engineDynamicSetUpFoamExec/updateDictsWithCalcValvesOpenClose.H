//- Update engineControlDict dictionary

Info << "\n Update engineControlDict with computed EVO, IVO, EVC and IVC " << endl;

dynamicTimesDict.remove("EVO");
dynamicTimesDict.add("EVO",EVO);

dynamicTimesDict.remove("IVO");
dynamicTimesDict.add("IVO",IVO);

dynamicTimesDict.remove("EVC");
dynamicTimesDict.add("EVC",EVC);

dynamicTimesDict.remove("IVC");
dynamicTimesDict.add("IVC",IVC);

dynamicTimesDict.regIOobject::write();

cmd = "cp " + tempControlFileName + " " + controlFileName;
Info << "cmd = " << cmd << endl;
systemc(cmd);
