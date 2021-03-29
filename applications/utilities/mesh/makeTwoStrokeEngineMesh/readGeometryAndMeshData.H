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

scalarField rCyls(meshParametersDict.lookup("rCyls"));

scalar cD00(readScalar(meshParametersDict.lookup("cR00")));

scalar r00 = cD00 * rCyls[0];

scalarField rCylsAll(0);
rCylsAll.append(r00);

forAll(rCyls, di)
{
    rCylsAll.append(rCyls[di]);
}

scalarField hCyls(meshParametersDict.lookup("hCyls"));

Info << "hCyls = " << hCyls << endl;

scalar z0(readScalar(meshParametersDict.lookup("z0")));

label nLevels = hCyls.size();

label nRoundPerLevel = 4;

PtrList<scalarField> Cdiams(nLevels);
forAll(Cdiams, diami)
{
    Cdiams.set
    (
        diami,
        new scalarField(meshParametersDict.lookup("Cdiams"+Foam::name(diami)))
    );
}

scalar deltax(readScalar(meshParametersDict.lookup("deltax")));
scalarField deltaxr(meshParametersDict.lookup("deltaxr"));
scalarField deltaZ(meshParametersDict.lookup("deltaZ"));