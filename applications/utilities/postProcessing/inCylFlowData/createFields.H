
autoPtr<psiReactionThermo> pThermo
(
    psiReactionThermo::New(mesh)
);

psiReactionThermo& thermo = pThermo();


basicSpecieMixture& composition = thermo.composition();
//dictionary dataDict(thermo.subDict("thermodynamicProperties"));
dictionary dataDict(thermo);
gasHThermoPhysics fuel = dataDict.subDict("fuel");
gasHThermoPhysics N2 = dataDict.subDict("N2");
gasHThermoPhysics O2 = dataDict.subDict("O2");
gasHThermoPhysics H2O = dataDict.subDict("H2O");
gasHThermoPhysics CO2 = dataDict.subDict("CO2");

word NOcomp("NO");
if(thermo.found("NOcomp"))
{
    NOcomp = word(thermo.lookup("NOcomp"));
    gasHThermoPhysics NO = dataDict.subDict(NOcomp);
}

word Ocomp("O");
if(thermo.found("Ocomp"))
{
    Ocomp = word(thermo.lookup("Ocomp"));
    gasHThermoPhysics O = dataDict.subDict(Ocomp);
}

word OHcomp("OH");
if(thermo.found("OHcomp"))
{
    OHcomp = word(thermo.lookup("OHcomp"));
    gasHThermoPhysics OH = dataDict.subDict(OHcomp);
}

word Hcomp("H");
if(thermo.found("Hcomp"))
{
    Hcomp = word(thermo.lookup("Hcomp"));
    gasHThermoPhysics H = dataDict.subDict(Hcomp);
}

word COcomp("CO");
if(thermo.found("COcomp"))
{
    COcomp = word(thermo.lookup("COcomp"));
    gasHThermoPhysics CO = dataDict.subDict(COcomp);
}

word H2comp("H2");
if(thermo.found("H2comp"))
{
    H2comp = word(thermo.lookup("H2comp"));
    gasHThermoPhysics H2 = dataDict.subDict(H2comp);
}

word Ncomp("N");
if(thermo.found("Ncomp"))
{
    Ncomp = word(thermo.lookup("Ncomp"));
    gasHThermoPhysics N = dataDict.subDict(Ncomp);
}

//#include "createSpecies.H" 

IOdictionary thermophysicalProperties
(
        IOobject
        (
            "thermophysicalProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
);

scalar n = 0;
scalar m = 0;

if(thermo.found("nFuelSpecies"))
{
    
    n = 
    (
       readScalar(thermophysicalProperties.lookup("nfuelGlobal"))
    );

    m = 
    (
       readScalar(thermophysicalProperties.lookup("mfuelGlobal"))
    );

    m = m/2.0;

}
else
{

    n = 
    (
       readScalar(thermophysicalProperties.lookup("nfuel"))
    );

    m = 
    (
       readScalar(thermophysicalProperties.lookup("mfuel"))
    );


}



scalar externalEGR = 0;

if(thermophysicalProperties.found("externalEGR"))
{    
    externalEGR = readScalar(thermophysicalProperties.lookup("externalEGR"));
}


scalar IVC = -GREAT;

if(thermophysicalProperties.found("IVC"))
{    
    IVC = readScalar(thermophysicalProperties.lookup("IVC"));
}



/*dimensionedScalar stoichiometricAirFuelMassRatio("0", dimless, 0.0);

{
    scalar stoicO2 = n + m/2.0;
    scalar stoicN2 = (0.79/0.21)*(n + m/2.0);
    scalar stoicCO2 = n;
    scalar stoicH2O = m;

    gasHThermoPhysics oxidant
    (
        "oxidant",
        stoicO2*O2
      + stoicN2*N2
    );

    stoichiometricAirFuelMassRatio =
    dimensionedScalar
    (
        "stoichiometricAirFuelMassRatio",
        dimless,
        (oxidant.W()*oxidant.nMoles())/fuel.W()
    );

    Info << "Computed stoichiometric air/fuel mass ratio = " << stoichiometricAirFuelMassRatio.value() <<
    endl;

}*/



IOdictionary combustionProperties
(
    IOobject
    (
        "combustionProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);


volScalarField rho
(
    IOobject
    (
        "rho",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
//    mesh
    thermo.rho()
);


Info<< "Reading field U\n" << endl;
volVectorField U
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);



volScalarField& p = thermo.p();
const volScalarField& psi = thermo.psi();

const volScalarField& T = thermo.T();

volScalarField& hs = thermo.he();

#include "compressibleCreatePhi.H" 


// mixture fraction variance
dimensionedScalar Cchi
(
   combustionProperties.lookup("Cchi")
);

volScalarField Z2
(
    IOobject
    (
        "Z2",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

volScalarField Chi
(
    IOobject
    (
        "Chi",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero",dimless/dimTime, 0.0)
);

scalarField lambdaValues
(
    thermo.lookup("lambdaValues")
);


