// * * * * Create variables to handle the outputs of PRE-CHAMBER ENGINE configurations * * * * //

bool foundPrechamber(false);
word prechamberZoneName("zeroCells");

if
(
    #ifdef _isEngineSolver
        runTime.engineDict().found("prechamberZoneName")
    #else
        combustionProperties.found("prechamberZoneName")
    #endif
)
{
    //- Read prechabmer zone name
    #ifdef _isEngineSolver
        prechamberZoneName = word(runTime.engineDict().lookup("prechamberZoneName"));
    #else
        prechamberZoneName = word(combustionProperties.lookup("prechamberZoneName"));
    #endif

    Info << "Prechamber zone name declared as : " << prechamberZoneName << endl;
    
    
    //- Define prechamber flags
    foundPrechamber = true;

    
    //- Detect prechamber cellZone
    
    label prechamberZoneID = mesh.cellZones().findZoneID(prechamberZoneName);

    if(prechamberZoneID > -1)
    {
        Info << "Found prechamber zone called : " << prechamberZoneName << endl;
    }
    else
    {
        FatalErrorIn(args.executable())
            << "NOT found prechamber zone called : " << prechamberZoneName << nl << nl
            << "----> DEFINE it (e.g. with topoSet utility) before running the simulation!" << nl << nl
            << exit(FatalError);
    }
}


DynamicList<label> preChamberCells;
DynamicList<label> chamberCells;
boolList isPrechamber(0);
    



#include "updatePreMainChambersCells.H"

//- Pre chamber main output data

OFstream pPreChamberAv(path+"/p.PC");
OFstream tPreChamberAv(path+"/t.PC");
OFstream kPreChamberAv(path+"/k.PC");
OFstream epsPreChamberAv(path+"/eps.PC");
OFstream upPreChamberAv(path+"/up.PC");
OFstream burntMassPreChamberAv(path+"/mb.PC");
OFstream burntFracPreChamberAv(path+"/xb.PC");
OFstream massPreChamberAv(path+"/mass.PC");
OFstream volPreChamberAv(path+"/vol.PC");

OFstream ZPreChamberAv(path+"/Zphi.PC");
    
OFstream lTurbPreChamberAv(path+"/lTurb.PC");
OFstream lflamePreChamberAv(path+"/lFlame.PC");
OFstream DaPreChamberAv(path+"/Da.PC");



//- Main chamber main output data

OFstream pMainChamberAv(path+"/p.MC");
OFstream tMainChamberAv(path+"/t.MC");
OFstream kMainChamberAv(path+"/k.MC");
OFstream epsMainChamberAv(path+"/eps.MC");
OFstream upMainChamberAv(path+"/up.MC");
OFstream burntMassMainChamberAv(path+"/mb.MC");
OFstream burntFracMainChamberAv(path+"/xb.MC");
OFstream massMainChamberAv(path+"/mass.MC");
OFstream volMainChamberAv(path+"/vol.MC");

OFstream ZMainChamberAv(path+"/Zphi.MC");
    
OFstream lTurbMainChamberAv(path+"/lTurb.MC");
OFstream lflameMainChamberAv(path+"/lFlame.MC");
OFstream DaMainChamberAv(path+"/Da.MC");

OFstream maxCMCOut(path+"/maxC.MC");



List<OFstream*> jetPenetrations(ign.sites().size());

forAll(jetPenetrations, kk)
{
    jetPenetrations[kk] = new OFstream(path+"/jetPenetration"+Foam::name(kk)+extension);
}


OFstream flamePenetration(path+"/flameLength"+extension);



//- Create total mass output for each species in pre- and main-chambers
mkDir(path/"chambersSpecies");

List<OFstream*> speciesTotMassPreChamber(Y.size());
List<OFstream*> tracersTotMassPreChamber(Ytracers.size());

List<OFstream*> speciesTotMassMainChamber(Y.size());
List<OFstream*> tracersTotMassMainChamber(Ytracers.size());


forAll(speciesTotMassPreChamber, kk)
{
    speciesTotMassPreChamber[kk] = new OFstream(path/"chambersSpecies"/"tot."+Y[kk].name()+".mass.PC");
}

forAll(tracersTotMassPreChamber, kk)
{
    tracersTotMassPreChamber[kk] = new OFstream(path/"chambersSpecies"/"totTr."+Ytracers[kk].name()+".mass.PC");
}

forAll(speciesTotMassMainChamber, kk)
{
    speciesTotMassMainChamber[kk] = new OFstream(path/"chambersSpecies"/"tot."+Y[kk].name()+".mass.MC");
}

forAll(tracersTotMassMainChamber, kk)
{
    tracersTotMassMainChamber[kk] = new OFstream(path/"chambersSpecies"/"totTr."+Ytracers[kk].name()+".mass.MC");
}



//- Calculate initial pre-chamber and main-chamber masses
scalar mPC0 = 0;
scalar mMC0 = 0;

{
    volScalarField oneF
    (
        IOobject
        (
            "oneF",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("one", dimless, 1.0),
        zeroGradientFvPatchScalarField::typeName
    );


    mPC0 = chamberMassIntegral(rho,  oneF, mesh, preChamberCells);
    mMC0 =  chamberMassIntegral(rho,  oneF, mesh, chamberCells);
}


volScalarField pTot
(
    IOobject
    (
        "pTot",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("one", dimPressure, 0.0),
    zeroGradientFvPatchScalarField::typeName
);


if(!foundPrechamber)
{
    Info << "Prechamber not found:" << endl;  

    pTot.writeOpt() = IOobject::NO_WRITE;  
    
    Info << "   volScalarField " << pTot.name() << " will not be written" << endl;
}
else
{
    Info << "Prechamber found:" << endl; 
    
    Info << "   volScalarField " << pTot.name() << " will be written" << endl;
}




