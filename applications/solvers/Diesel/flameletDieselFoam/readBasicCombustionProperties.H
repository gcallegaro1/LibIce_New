#define _readCombustionProperties

IOdictionary combustionProperties
(
    IOobject
    (
        "combustionProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    )
);


dimensionedScalar Cchi("Cchi", dimless, 2.0);

if(combustionProperties.found("Cchi"))
{
    Cchi = combustionProperties.lookup("Cchi");
}

dimensionedScalar Sct("Sct", dimless, 1.0);

if(combustionProperties.found("Sct"))
{
    Sct = combustionProperties.lookup("Sct");
}

dimensionedScalar ScZ2("ScZ2", Sct);

if(combustionProperties.found("ScZ2"))
{
    ScZ2 = combustionProperties.lookup("ScZ2");
}

dimensionedScalar Scc("Scc", Sct);

if(combustionProperties.found("Scc"))
{
    Scc = combustionProperties.lookup("Scc");
}

dimensionedScalar rScc = 1.0 / Scc;
dimensionedScalar rSct = 1.0 / Sct;
dimensionedScalar rScZ2 = 1.0 / ScZ2;

Switch includeSprayOnVariance(false);

if(combustionProperties.found("includeSprayOnVariance"))
{
    includeSprayOnVariance = Switch(combustionProperties.lookup("includeSprayOnVariance"));
}
