//- Update engineControlDict dictionary

Info << "\n Update engineControlDict with computed SOI and EOI " << endl;

dynamicTimesDict.remove("SOI");
dynamicTimesDict.add("SOI",SOI);

dynamicTimesDict.remove("EOI");
dynamicTimesDict.add("EOI",EOI);
dynamicTimesDict.regIOobject::write();

cmd = "cp " + tempControlFileName + " " + controlFileName;
Info << "cmd = " << cmd << endl;
systemc(cmd);
