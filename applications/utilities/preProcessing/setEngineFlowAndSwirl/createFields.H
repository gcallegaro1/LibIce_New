Info<< "Reading combustion properties\n" << endl;

IOdictionary engineGeometry
(
    IOobject
    (
        "engineGeometry",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

vector swirlAxis
(
    engineGeometry.lookup("swirlAxis")
);

vector swirlCenter
(
    engineGeometry.lookup("swirlCenter")
);

dimensionedScalar swirlRPMRatio
(
    engineGeometry.lookup("swirlRPMRatio")
);

dimensionedScalar swirlProfile
(
    engineGeometry.lookup("swirlProfile")
);

dimensionedScalar bore
(
    engineGeometry.lookup("bore")
);

dimensionedScalar stroke
(
    engineGeometry.lookup("stroke")
);


scalar Cup
(
    readScalar(engineGeometry.lookup("Cup"))
);

scalar CL
(
    readScalar(engineGeometry.lookup("CL"))
);

Switch initUz(engineGeometry.lookupOrDefault("initUz", true));

dimensionedScalar rpm(engineGeometry.lookupOrDefault("rpm", dimensionedScalar("zero", dimless/dimTime, 0.0)));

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



vector zT = swirlAxis;
vector yT = vector(0, zT.z(), -zT.y());
vector xT = vector
(
    zT.y()*zT.y() + zT.z()*zT.z(),
    -zT.x()*zT.y(),
    -zT.x()*zT.z()
);

// if swirl is around (1, 0, 0) we have to find another transformation
if (mag(yT) < SMALL)
{
    yT = vector(zT.y(), -zT.x(), 0);
    xT = vector(-zT.x()*zT.z(), -zT.y()*zT.z(), zT.x()*zT.x() + zT.y()*zT.y());
}

//swirlAxis doesn't have to be of unit length.
xT /= mag(xT);
yT /= mag(yT);
zT /= mag(zT);

autoPtr<psiReactionThermo> pThermo(psiReactionThermo::New(mesh));
psiReactionThermo& thermo = pThermo();
thermo.validate(args.executable(), "h", "e");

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


volScalarField& p = thermo.p();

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
    thermo.rho()
);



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

