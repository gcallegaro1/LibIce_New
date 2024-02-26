

label nStochasticFields(readLabel(combustionProperties.lookup("nStochasticFields")));

Info << "Creating " << nStochasticFields << " Eulerian stochastic fields" << endl;

if(nStochasticFields < 1)
{
    FatalErrorIn("Number of stochastic fields must be higher than 1") << abort(FatalError);
}

Switch writeStochasticFields("true");

if(combustionProperties.found("writeStochasticFields"))
{
    writeStochasticFields = Switch(combustionProperties.lookup("writeStochasticFields"));
}


volScalarField SPDFZ2
(
    IOobject
    (
        "SPDFZ2",
        mesh.time().timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    Z2
);

volScalarField SPDFT2
(
    IOobject
    (
        "SPDFT2",
        mesh.time().timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField SPDFc2
(
    IOobject
    (
        "SPDFc2",
        mesh.time().timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    c2
);

volScalarField SPDFZMean
(
    IOobject
    (
        "SPDFZMean",
        mesh.time().timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    Z
);

#ifdef _dualFuelDualTable

volScalarField SPDFZFuel1Mean
(
    IOobject
    (
        "SPDFZFuel1Mean",
        mesh.time().timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    ZFuel1
);

volScalarField SPDFZFuel2Mean
(
    IOobject
    (
        "SPDFZFuel2Mean",
        mesh.time().timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    ZFuel2
);
#endif

#include "createSPDFSpecies.H"

#include "createSPDFThermo.H"

scalar WienerReductionCoeff(1.0);

scalar CPhi(readScalar(combustionProperties.lookup("CPhi")));

if(nStochasticFields == 1)
{
    CPhi = 0.0;
}

Switch enforceMassConservation(false);
if(combustionProperties.found("enforceMassConservation"))
{
    enforceMassConservation = Switch(combustionProperties.lookup("enforceMassConservation"));
}

Switch EMCFC2(false);
if(combustionProperties.found("EMCFC2"))
{
    EMCFC2 = Switch(combustionProperties.lookup("EMCFC2"));
}


Switch fullRandom(false);

if(combustionProperties.found("fullRandom"))
{
    fullRandom = Switch(combustionProperties.lookup("fullRandom"));
}

Switch dichotomic(false);

if(combustionProperties.found("dichotomic"))
{
    dichotomic = Switch(combustionProperties.lookup("dichotomic"));
}

if(combustionProperties.found("WienerReductionCoeff"))
{
    WienerReductionCoeff = readScalar(combustionProperties.lookup("WienerReductionCoeff"));
}

label nWienerIterations(1);

if(combustionProperties.found("nWienerIterations"))
{
    nWienerIterations = readLabel(combustionProperties.lookup("nWienerIterations"));
}

scalar maxWCoeff(1);

if(combustionProperties.found("maxWCoeff"))
{
    maxWCoeff = readScalar(combustionProperties.lookup("maxWCoeff"));
}

scalar maxMut(GREAT);

if(combustionProperties.found("maxMut"))
{
    maxMut = readScalar(combustionProperties.lookup("maxMut"));
}


/*
IOdictionary RASProperties
(
    IOobject
    (
        "RASProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    )
);
*/

scalar Prt(1.0);

/*
word turbulenceModelName(RASProperties.lookup("RASModel"));

if(RASProperties.found(turbulenceModelName))
{
    dictionary turbulenceModel(RASProperties.subDict(turbulenceModelName));
    if(turbulenceModel.found("Prt"))
    {
        Prt = readScalar(turbulenceModel.lookup("Prt"));
    }
}
*/

vector sumWiVector = vector::zero;

bool firstTime = true;

vectorField Wglobal(nStochasticFields, vector::zero);


scalar WienerMean = 0.0;
scalar WienerVariance = 0.0;
scalar WienerSamples = 0.0;
scalar WienerSumSquare = 0.0;
scalar WienerSum = 0.0;


scalar totalEvaporatedMass = 0.0;

scalar maxDeltaTemperature(50);

if(combustionProperties.found("maxDeltaTemperature"))
{
    maxDeltaTemperature = readScalar(combustionProperties.lookup("maxDeltaTemperature"));
}

wordList limitingSpecies(0);

if(combustionProperties.found("limitingSpecies"))
{
    limitingSpecies = wordList(combustionProperties.lookup("limitingSpecies"));
}

scalarField limitingDeltaY(0);

if(combustionProperties.found("limitingDeltaY"))
{
    limitingDeltaY = scalarField(combustionProperties.lookup("limitingDeltaY"));
}

if(limitingSpecies.size() != limitingDeltaY.size())
{
    FatalErrorIn("Size of limiting species must be equal to the size of limitingDeltaY") << abort(FatalError);
}

boolList isLimiting(Y.size(), false);
scalarField maxDeltaY(Y.size(), GREAT);

forAll(isLimiting, kk)
{
    forAll(limitingSpecies, jj)
    {
        if(limitingSpecies[jj] == Y[kk].name())
        {
            isLimiting[kk] = true;
            maxDeltaY[kk] = limitingDeltaY[jj];
        }
    }
}

scalar maxDeltaZ(GREAT);

if(combustionProperties.found("maxDeltaZ"))
{
    maxDeltaZ = readScalar(combustionProperties.lookup("maxDeltaZ"));
}

scalar maxDeltaSpecies(1.0);

if(combustionProperties.found("maxDeltaSpecies"))
{
    maxDeltaSpecies = readScalar(combustionProperties.lookup("maxDeltaSpecies"));
}
maxDeltaSpecies = min(maxDeltaSpecies, 1.0);

scalarField dichotomicSum(nStochasticFields, 0);

scalarField dichotomicSumX(nStochasticFields, 0);
scalarField dichotomicSumY(nStochasticFields, 0);
scalarField dichotomicSumZ(nStochasticFields, 0);

scalarField GaussX(nStochasticFields,-1);
scalarField GaussY(nStochasticFields,-1);
scalarField GaussZ(nStochasticFields,-1);

for(label kk = nStochasticFields/2; kk < nStochasticFields; kk++)
{
    GaussX[kk] = 1;
    GaussY[kk] = 1;
    GaussZ[kk] = 1;
}

label nResetIter = INT_MAX;
label curIter = 0;

if(combustionProperties.found("nResetIter"))
{
    nResetIter = readLabel(combustionProperties.lookup("nResetIter"));
}

Info<< nl << "create thermophysic of the stochastic fields" << endl;

Info<< "*** creating " << nStochasticFields << " stochastic fields " << endl;

List < vector > eta_sf(nStochasticFields);
forAll(eta_sf,nsf) eta_sf[nsf] = vector (0,0,0);

vector sum_eta (0,0,0);
List < vector > sum_eta_sf(nStochasticFields);
forAll(sum_eta_sf,nsf) sum_eta_sf[nsf] = vector (0,0,0);

scalar tot_eta = 0;
scalar mean_eta =0;

/*
fileName XYpath = "XY"+args.globalCaseName();
mkDir(XYpath);
OFstream WienerWalk_out(XYpath+"/WienerWalkAllFields_"+runTime.timeName());

List<OFstream*> WienerWalkEachField_Out(nStochasticFields);

forAll(WienerWalkEachField_Out, nsf)
{
    WienerWalkEachField_Out[nsf] = new OFstream(XYpath+"/WienerWalk_"+Foam::name(nsf)+"_"+runTime.timeName());
}

WienerWalk_out << "# time " <<tab<< " x-direction "<<tab<< "y-direction"<<tab<<"z-direction"<< tab<<" mean " <<endl;
*/
Switch dichotomicVectorsSym(combustionProperties.lookupOrDefault(("dichotomicVectorsSym"), false));


#ifdef _dualFuelDualTable

volScalarField magGradRho
(
    IOobject
    (
        "magGradRho",
        mesh.time().timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimDensity/dimLength, 0.0)
);

#endif

scalar ignitionTime(runTime.value());

if(combustionProperties.found("ignitionTime"))
{
    ignitionTime = readScalar(combustionProperties.lookup("ignitionTime"));
}

#ifdef _useRandomPolimi
mtRandom mtRndGen(label(0));
#endif
