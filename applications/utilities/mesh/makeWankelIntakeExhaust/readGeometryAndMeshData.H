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

dictionary meshParametersDict(engineGeometry.subDict("meshParameters"));

scalar rRotor = dimensionedScalar(engineGeometry.lookup("rotorRadius")).value();
scalar ecc = dimensionedScalar(engineGeometry.lookup("eccentricity")).value();
scalar clearance = dimensionedScalar(engineGeometry.lookup("clearance")).value();
scalar thickness = dimensionedScalar(engineGeometry.lookup("thickness")).value();
scalar y0Stator = readScalar(meshParametersDict.lookup("y0Stator"));

scalar thetaIntakeDeg = readScalar(meshParametersDict.lookup("thetaIntakeDeg"));
scalar thetaExhaustDeg = readScalar(meshParametersDict.lookup("thetaExhaustDeg"));

scalar thetaIntake = constant::mathematical::pi*thetaIntakeDeg/180.0;
scalar thetaExhaust = constant::mathematical::pi*thetaExhaustDeg/180.0;

scalar dIntake = readScalar(meshParametersDict.lookup("dIntake"));
scalar dExhaust = readScalar(meshParametersDict.lookup("dExhaust"));

scalar lIntake = readScalar(meshParametersDict.lookup("lIntake"));
scalar lExhaust = readScalar(meshParametersDict.lookup("lExhaust"));

scalar nxyIntake = readLabel(meshParametersDict.lookup("nxyIntake"));
scalar nxyExhaust = readLabel(meshParametersDict.lookup("nxyExhaust"));

scalar nzIntake = readLabel(meshParametersDict.lookup("nzIntake"));
scalar nzExhaust = readLabel(meshParametersDict.lookup("nzIntake"));

scalar intakeOffset = readScalar(meshParametersDict.lookup("intakeOffset"));
scalar exhaustOffset = readScalar(meshParametersDict.lookup("exhaustOffset"));

scalar sqRatioIntake = readScalar(meshParametersDict.lookup("sqRatioIntake"));
scalar sqRatioExhaust = readScalar(meshParametersDict.lookup("sqRatioExhaust"));


label nSparks = (meshParametersDict.lookupOrDefault("nSparks", 0));
scalarField dSparks(0);
scalarField hSparks(0);
scalarField thetaSparks(0);
scalarField ySparks(0);
scalar sqRatioSparks = 0;
label nxySparks = 0;
label nzSparks = 0;

if(nSparks > 0)
{
    dSparks = scalarField(meshParametersDict.lookup("dSparks"));
    hSparks = scalarField(meshParametersDict.lookup("hSparks"));
    thetaSparks = scalarField(meshParametersDict.lookup("thetaSparksDeg"));
    thetaSparks *= constant::mathematical::pi/180.0;
    ySparks = scalarField(meshParametersDict.lookup("ySparks"));
    sqRatioSparks = readScalar(meshParametersDict.lookup("sqRatioSparks"));
    nxySparks = readLabel(meshParametersDict.lookup("nxySparks"));
    nzSparks = readLabel(meshParametersDict.lookup("nzSparks"));
}

if(dSparks.size() != nSparks)
{
    FatalErrorIn("size of dSparks not equal to the number of sparks: ") << nSparks << abort(FatalError);
}
if(hSparks.size() != nSparks)
{
    FatalErrorIn("size of hSparks not equal to the number of sparks: ") << nSparks << abort(FatalError);
}
if(thetaSparks.size() != nSparks)
{
    FatalErrorIn("size of thetaSparks not equal to the number of sparks: ") << nSparks << abort(FatalError);
}
if(ySparks.size() != nSparks)
{
    FatalErrorIn("size of ySparks not equal to the number of sparks: ") << nSparks << abort(FatalError);
}

Switch extrudeIntake(meshParametersDict.lookup("extrudeIntake"));
Switch extrudeExhaust(meshParametersDict.lookup("extrudeExhaust"));

label nLayersExtrudeIntake = 0;
scalar lExtrudeIntake = 0;
label nLayersExtrudeExhaust = 0;
scalar lExtrudeExhaust = 0;

if(extrudeIntake)
{
   nLayersExtrudeIntake =  readLabel(meshParametersDict.lookup("nLayersExtrudeIntake"));
   lExtrudeIntake =  readScalar(meshParametersDict.lookup("lExtrudeIntake"));
}

if(extrudeExhaust)
{
   nLayersExtrudeExhaust =  readLabel(meshParametersDict.lookup("nLayersExtrudeExhaust"));
   lExtrudeExhaust =  readScalar(meshParametersDict.lookup("lExtrudeExhaust"));
}


