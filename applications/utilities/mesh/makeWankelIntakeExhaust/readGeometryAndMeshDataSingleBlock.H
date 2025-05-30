scalar yMin(readScalar(meshParametersDict.lookup("yMin")));
scalar yMax(readScalar(meshParametersDict.lookup("yMax")));
scalar zMax(readScalar(meshParametersDict.lookup("zMax")));

label nxSingleBlock(readLabel(meshParametersDict.lookup("nxSingleBlock")));
label nySingleBlock(readLabel(meshParametersDict.lookup("nySingleBlock")));
label nzSingleBlock(readLabel(meshParametersDict.lookup("nzSingleBlock")));


label nxExtrudedExhaust = readLabel(meshParametersDict.lookup("nxExtrudedExhaust"));
label nxExtrudedIntake = readLabel(meshParametersDict.lookup("nxExtrudedIntake"));

scalar deltaXExtrudedIntake = readScalar(meshParametersDict.lookup("deltaXExtrudedIntake"));
scalar deltaXExtrudedExhaust = readScalar(meshParametersDict.lookup("deltaXExtrudedExhaust"));

