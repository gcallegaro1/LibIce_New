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

label nHoles(readLabel(meshParametersDict.lookup("nHoles")));
label nPointsPerPolygon = nHoles + 1;

// prechamber reference radii

scalar d2(readScalar(meshParametersDict.lookup("d2")));
scalar d1(readScalar(meshParametersDict.lookup("d1")));
scalar dDelta(readScalar(meshParametersDict.lookup("dDelta")));

scalar cD0 = 0.1;

if(meshParametersDict.found("cD0"))
{
    cD0 = readScalar(meshParametersDict.lookup("cD0"));
}

scalar d0 = cD0 * d2;

if(d0 > d1)
{
    FatalErrorIn("minimum inner diameter lower than d1, please reduce CD0") << abort(FatalError);
}

scalar z0(readScalar(meshParametersDict.lookup("z0")));
scalar thck(readScalar(meshParametersDict.lookup("thck")));
scalar z1 = z0 + thck;

scalar rPrechamberTop(readScalar(meshParametersDict.lookup("rPrechamberTop")));

scalar d0Top = (d0 ) * rPrechamberTop;
scalar d1Top = (d1 ) * rPrechamberTop;
scalar d2Top = (d2 ) * rPrechamberTop;

scalar z2(readScalar(meshParametersDict.lookup("z2")));
scalar z3(readScalar(meshParametersDict.lookup("z3")));
scalar delta(readScalar(meshParametersDict.lookup("delta")));

scalarField theta2(meshParametersDict.lookup("theta2"));

scalar deltaTheta1(readScalar(meshParametersDict.lookup("deltaTheta1")));
scalar deltaTheta0(readScalar(meshParametersDict.lookup("deltaTheta0")));

scalarField theta1 = theta2 + deltaTheta1;
scalarField theta0 = theta1 - deltaTheta0;

labelList n((meshParametersDict.lookup("nMeshResolution")));

labelList m((meshParametersDict.lookup("mMeshResolution")));

label mul(readLabel(meshParametersDict.lookup("meshSizeMultiplier")));

n = mul*n;

labelList nz(meshParametersDict.lookup("nzMeshResolution"));

label nRotPoints(readLabel(meshParametersDict.lookup("nRotPoints")));

theta0 = theta0 * constant::mathematical::pi / 180.0;
theta1 = theta1 * constant::mathematical::pi / 180.0;
theta2 = theta2 * constant::mathematical::pi / 180.0;

scalarField pointsd0x = d0 * cos(theta0);
scalarField pointsd0y = d0 * sin(theta0);

scalarField pointsd1x = d1 * cos(theta1);
scalarField pointsd1y = d1 * sin(theta1);

scalarField pointsd2x = d2 * cos(theta2);
scalarField pointsd2y = d2 * sin(theta2);

scalarField pointsd1xDelta = (d1 + dDelta) * cos(theta1);
scalarField pointsd1yDelta = (d1 + dDelta) * sin(theta1);

scalarField pointsd2xDelta = (d2 + dDelta) * cos(theta2);
scalarField pointsd2yDelta = (d2 + dDelta) * sin(theta2);

scalarField pointsd0Topx = d0Top * cos(theta0);
scalarField pointsd0Topy = d0Top * sin(theta0);

scalarField pointsd1Topx = d1Top * cos(theta1);
scalarField pointsd1Topy = d1Top * sin(theta1);

scalarField pointsd2Topx = d2Top * cos(theta2);
scalarField pointsd2Topy = d2Top * sin(theta2);

Switch addCylArcs(meshParametersDict.lookupOrDefault("addCylArcs", false));

scalar rCylMul = 1.0;

if(meshParametersDict.found("rCylMul"))
{
    rCylMul = readScalar(meshParametersDict.lookup("rCylMul"));
}

scalarField rMul(theta2.size(), 1.0);

bool setMul = true;
forAll(rMul, multi)
{
    if(setMul == true)
    {
        rMul[multi] = rCylMul;
        setMul = false;
    }
    else
    {
        setMul = true;
    }
}

Info << "rMul = " << rMul << endl;


