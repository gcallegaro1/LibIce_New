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
scalar apexAngle = readScalar(meshParametersDict.lookup("apexAngle"));

label Nx = readLabel(meshParametersDict.lookup("Nx"));
label Ny = readLabel(meshParametersDict.lookup("Ny"));
label Nz = readLabel(meshParametersDict.lookup("Nz"));

scalar thetaResolution = readScalar(meshParametersDict.lookup("thetaResolution"));

scalar startTime = readScalar(meshParametersDict.lookup("startTime"));
scalar endTime = readScalar(meshParametersDict.lookup("endTime"));

label nMesh = (endTime - startTime)/thetaResolution + 1;

label pLineResolution = readLabel(meshParametersDict.lookup("pLineResolution"));

Info << "Wankel mesh generation will start at : " << startTime << " deg and finish at : " << endTime << " deg. Resolution is " << thetaResolution  << endl;

scalarField thetaAngles(nMesh);

scalar deltaTheta((endTime-startTime)/(nMesh-1));
Info << "deltaTheta = " << deltaTheta << endl;

forAll(thetaAngles, thetai)
{
    thetaAngles[thetai] = startTime + thetai * deltaTheta;
}

Info << "thetaAngles = " << thetaAngles << endl;

//thetaAngles.append(thetaAngles[0]);

Switch fullMesh(meshParametersDict.lookupOrDefault("fullMesh", false));
Switch mergeMesh(meshParametersDict.lookupOrDefault("mergeMesh", false));
word caseToMerge("noCase");
Switch snapIntakeExhaust(false);
word ofSnappyVersion("8");
if(mergeMesh)
{
    caseToMerge = word(meshParametersDict.lookup("caseToMerge"));
    snapIntakeExhaust = word(meshParametersDict.lookup("snapHead"));
    ofSnappyVersion = word(meshParametersDict.lookup("ofSnappyVersion"));
}

Switch mergeProtrusion(meshParametersDict.lookupOrDefault("mergeProtrusion", false));

Switch includeProtrusions(meshParametersDict.lookupOrDefault("includeProtrusions", false));

Info << "includeProtrusions is : " << includeProtrusions << endl;

word caseProtrusion("noCase");
Switch snapProtrusion(false);

if(includeProtrusions)
{
    mergeProtrusion = true;
    caseProtrusion = word(meshParametersDict.lookup("caseProtrusion"));
    snapProtrusion = Switch(meshParametersDict.lookup("snapProtrusion"));
    
    Info << "protrusions included in the mesh" << endl;

}
else
{
   Info << "protrusions NOT included in the mesh" << endl;
}

Switch useAlternativeCreateBaffles(false);
if(meshParametersDict.found("useAlternativeCreateBaffles"))
{
    useAlternativeCreateBaffles = Switch(meshParametersDict.lookup("useAlternativeCreateBaffles"));
}

Switch setACMI(false);
if(mergeMesh || mergeProtrusion)
{
    setACMI = true;
}

Switch includeRotorGeometry(meshParametersDict.lookupOrDefault("includeRotorGeometry", false));
word rotorGeometryFile("noRotor");
fileName rotorGeometryPath("noPath");

if(includeRotorGeometry)
{
    rotorGeometryFile = word(meshParametersDict.lookup("rotorGeometryFile"));
    rotorGeometryPath = fileName(meshParametersDict.lookup("rotorGeometryPath"));    
}

