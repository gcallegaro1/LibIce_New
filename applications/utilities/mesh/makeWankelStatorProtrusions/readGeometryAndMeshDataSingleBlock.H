/*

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

Switch includeSparks(meshParametersDict.lookupOrDefault("includeSparks", false));

*/

scalar thetaInitSpark = 0;
scalar thetaEndSpark = 0;

scalar yMinSpark = 0;
scalar yMaxSpark = 0;
scalar zMinSpark = 0;
label nxSparkBlock = 0;
label nySparkBlock = 0;
label nzSparkBlock = 0;

Switch includeSparks = true;

if(includeSparks)
{

    yMinSpark = (readScalar(meshParametersDict.lookup("yMinSpark")));
    yMaxSpark = (readScalar(meshParametersDict.lookup("yMaxSpark")));
    zMinSpark = (readScalar(meshParametersDict.lookup("zMinSpark")));

    nxSparkBlock = (readLabel(meshParametersDict.lookup("nxSparkSingleBlock")));
    nySparkBlock = (readLabel(meshParametersDict.lookup("nySparkSingleBlock")));
    nzSparkBlock = (readLabel(meshParametersDict.lookup("nzSparkSingleBlock")));


    scalar thetaInitSparkDeg = readScalar(meshParametersDict.lookup("thetaInitSparkDeg"));
    scalar thetaEndSparkDeg = readScalar(meshParametersDict.lookup("thetaEndSparkDeg"));

    thetaInitSpark = constant::mathematical::pi*thetaInitSparkDeg/180.0;
    thetaEndSpark = constant::mathematical::pi*thetaEndSparkDeg/180.0;

}
    
