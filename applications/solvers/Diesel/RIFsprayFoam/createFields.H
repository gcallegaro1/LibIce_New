#include "readGravitationalAcceleration.H"

Info<< "Reading thermophysical properties\n" << endl;
autoPtr<psiReactionThermo> pThermo(psiReactionThermo::New(mesh));
psiReactionThermo& thermo = pThermo();

Info << "pre validate" << endl;
thermo.validate(args.executable(), "ha", "ea");
Info << "post validate" << endl;
volScalarField& hea = thermo.he();


SLGThermo slgThermo(mesh, thermo);

basicSpecieMixture& composition = thermo.composition();
PtrList<volScalarField>& Y = composition.Y();

const word inertSpecie(thermo.lookup("inertSpecie"));
if (!composition.species().found(inertSpecie))
{
    FatalIOErrorIn(args.executable().c_str(), thermo)
        << "Inert specie " << inertSpecie << " not found in available species "
        << composition.species()
        << exit(FatalIOError);
}

Info << "Creating chemistry model" << endl;

IOdictionary chemistryProperties
(
    IOobject
    (
        "chemistryProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    )
);

/*
autoPtr<BasicChemistryModel<psiReactionThermo>> pChemistry
(
    BasicChemistryModel<psiReactionThermo>::New(thermo)
);

BasicChemistryModel<psiReactionThermo>& chemistry = pChemistry();
*/

//word inertSpecie(thermo.lookup("inertSpecie"));

if (!composition.contains(inertSpecie))
{
    FatalErrorIn(args.executable())
        << "Specified inert specie '" << inertSpecie << "' not found in "
        << "species list. Available species:" << composition.species()
        << exit(FatalError);
}

volScalarField rho
(
    IOobject
    (
        "rho",
        runTime.timeName(),
        mesh
    ),
    thermo.rho()
);

rho.writeOpt() = IOobject::AUTO_WRITE;


dimensionedScalar rhoMax
(
    dimensionedScalar::lookupOrDefault
    (
        "rhoMax",
        pimple.dict(),
        dimDensity,
        great
    )
);

dimensionedScalar rhoMin
(
    dimensionedScalar::lookupOrDefault
    (
        "rhoMin",
        pimple.dict(),
        dimDensity,
        0
    )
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
//const volScalarField& psi = thermo.psi();
//const volScalarField& T = thermo.T();
volScalarField& hs = thermo.he();

const volScalarField& mu = thermo.mu();

#include "compressibleCreatePhi.H"


surfaceScalarField meshFlux
(
    IOobject
    (
        "meshFlux",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("phi", phi.dimensions(), 0)
);

volScalarField kappa
(
    IOobject
    (
        "kappa",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0)
);



Info<< "Creating turbulence model\n" << endl;
autoPtr<compressible::momentumTransportModel> turbulence
(
    compressible::momentumTransportModel::New
    (
        rho,
        U,
        phi,
        thermo
    )
);


Info<< "Creating thermophysical transport model\n" << endl;
autoPtr<psiReactionThermophysicalTransportModel> thermophysicalTransport
(
    psiReactionThermophysicalTransportModel::New(turbulence(), thermo)
);


autoPtr<RASThermophysicalTransportModel<
        psiReactionThermophysicalTransportModel>>
RASthermophysicalTransport
(
    RASThermophysicalTransportModel<psiReactionThermophysicalTransportModel>::New(turbulence(), thermo)
);

thermophysicalTransport->correct();

typedef
    turbulenceThermophysicalTransportModels::eddyDiffusivity
    <
        RASThermophysicalTransportModel
        <
            psiReactionThermophysicalTransportModel
        >
    > RASeddyDiffusivity;

autoPtr <turbulenceThermophysicalTransportModels::eddyDiffusivity<RASThermophysicalTransportModel<psiReactionThermophysicalTransportModel>>>
RASthermophysicalTransporteddyDiffusivity
        (
            new RASeddyDiffusivity
            (
                "eddyDiffusivity",
                turbulence(),
                thermo,
                true
            )
        );


Info<< "Creating field DpDt\n" << endl;
volScalarField DpDt
(
    fvc::DDt(surfaceScalarField("phiU", phi/fvc::interpolate(rho)), p)
);

Info << "phi max = " << max(phi).value() << ", phi min = " << min(phi).value() << ", p max = " << max(p).value() << ", p min = " << min(p).value() << endl;

Info << "INITIAL: max DpDt = " << max(DpDt).value() << ", min DpDt = " << max(DpDt).value() << ", integrated = " << fvc::domainIntegrate(DpDt).value() <<  endl;

volScalarField dpdtTot
(
    IOobject
    (
        "dpdtTot",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", p.dimensions()/dimTime, 0.0),
    zeroGradientFvPatchScalarField::typeName
);


multivariateSurfaceInterpolationScheme<scalar>::fieldTable fields;

DimensionedField<scalar, volMesh> chemistrySh
(
    IOobject
    (
        "chemistry::Sh",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("chemistrySh", dimEnergy/dimTime/dimVolume, 0.0)
);

volScalarField sootCFD
(
    IOobject
    (
        "sootCFD",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField nsootCFD
(
    IOobject
    (
        "nsootCFD",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField fvCFD
(
    IOobject
    (
        "fvCFD",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

Info<< "Creating field kinetic energy K\n" << endl;
volScalarField K("K", 0.5*magSqr(U));

Switch solveStagnationEnthalpy(false);
if(thermo.found("solveStagnationEnthalpy"))
{
    solveStagnationEnthalpy = Switch(thermo.lookup("solveStagnationEnthalpy"));
}

#include "createMRF.H"

#include "createFieldRefs.H"

#include "createGasProperties.H"

//#include "createEnthalpy.H"

#ifdef _withSpray
    #include "createClouds.H"
#endif

//#include "createRadiationModel.H"
#include "createFvOptions.H"

fields.add(hs);

