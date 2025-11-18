#include "readGravitationalAcceleration.H"

Info<< "Reading thermophysical properties\n" << endl;
autoPtr<psiReactionThermo> pThermo(psiReactionThermo::New(mesh));
psiReactionThermo& thermo = pThermo();
thermo.validate(args.executable(), "h", "e");

SLGThermo slgThermo(mesh, thermo);

//basicMultiComponentMixture& composition = thermo.composition();

basicSpecieMixture& composition = thermo.composition();
PtrList<volScalarField>& Y = composition.Y();

word inertSpecie(thermo.lookup("inertSpecie"));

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


volScalarField Ydefault
(
    IOobject
    (
        "Ydefault",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh

);

 /*
 // mixture fraction
 volScalarField Z
 (
     IOobject
     (
         "Z",
         runTime.timeName(),
         mesh,
         IOobject::READ_IF_PRESENT,
         IOobject::AUTO_WRITE
     ),
     Ydefault
 );
// 
// // mixture fraction variance
// 
 volScalarField Z2
 (
     IOobject
     (
         "Z2",
         runTime.timeName(),
         mesh,
         IOobject::READ_IF_PRESENT,
         IOobject::AUTO_WRITE
     ),
     Ydefault
 );
 */

volScalarField ZFuel1
(
    IOobject
    (
        "ZFuel1",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    Ydefault
);

volScalarField ZFuel2
(
    IOobject
    (
        "ZFuel2",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    Ydefault
);

volScalarField Z2Fuel1
(
    IOobject
    (
        "Z2Fuel1",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    Ydefault
);

volScalarField Z2Fuel2
(
    IOobject
    (
        "Z2Fuel2",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    Ydefault
);


volScalarField segC2
(
    IOobject
    (
        "segC2",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0)
);

volScalarField segZ2
(
    IOobject
    (
        "segZ2",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0)
);

volScalarField segZ2Fuel1
(
    IOobject
    (
        "segZ2Fuel1",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0)
);

volScalarField segZ2Fuel2
(
    IOobject
    (
        "segZ2Fuel2",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0)
);

volScalarField Zsat
(
    IOobject
    (
        "Zsat",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    Ydefault
);

volScalarField& p = thermo.p();
//const volScalarField& psi = thermo.psi();
//const volScalarField& T = thermo.T();
volScalarField& hs = thermo.he();

#include "compressibleCreatePhi.H"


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
       

Info<< "Creating field dpdt\n" << endl;
volScalarField dpdt
(
    IOobject
    (
        "dpdt",
        runTime.timeName(),
        mesh
    ),
    mesh,
    dimensionedScalar(p.dimensions()/dimTime, 0)
);


Info<< "Creating field kinetic energy K\n" << endl;
volScalarField K("K", 0.5*magSqr(U));


volScalarField ChiC
(
    IOobject
    (
        "ChiC",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero",dimless/dimTime, 0.0),
    zeroGradientFvPatchScalarField::typeName
);


Info<< "Creating field DpDt\n" << endl;
/*
volScalarField DpDt =
    fvc::DDt(surfaceScalarField("phiU", phi/fvc::interpolate(rho)), p);
*/

volScalarField DpDt
(
    IOobject
    (
        "DpDt",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    fvc::DDt(surfaceScalarField("phiU", phi/fvc::interpolate(rho)), p)
);


/*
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
*/
multivariateSurfaceInterpolationScheme<scalar>::fieldTable fields;

forAll(Y, i)
{
    fields.add(Y[i]);
}
fields.add(hs);
fields.add(ZFuel1);
fields.add(ZFuel2);
//fields.add(Z);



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

/*
volScalarField outRoHR
(
    IOobject
    (
        "outRoHR",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("outRoHR", dimEnergy/dimTime/dimVolume, 0.0),
    zeroGradientFvPatchScalarField::typeName
);
*/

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
//    fvc::interpolate(rho) * fvc::meshPhi(U)
    mesh,
    dimensionedScalar("phi", phi.dimensions(), 0)
);

#include "createMRF.H"

#ifdef _withSpray
    #include "createClouds.H"
#endif
    
//#include "createRadiationModel.H"
#include "createFvOptions.H"

dimensionedScalar rhoMax
(
    dimensionedScalar
    (
        "rhoMax",
        dimDensity,
        great
    )
);

dimensionedScalar rhoMin
(
    dimensionedScalar
    (
        "rhoMin",
        dimDensity,
        0
    )
);


