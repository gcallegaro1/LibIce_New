PtrList<volScalarField> Yburnt(Y.size());

forAll(Yburnt, kk)
{

    IOobject Ytheader
    (
        "Yb" + Y[kk].name(),
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ
    );

    // check if field exists and can be read
    if (Ytheader.typeHeaderOk<volScalarField>(true))
    {

        Yburnt.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "Yb" + Y[kk].name(),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh
            )
        );

        Info << "READ Yb" << Y[kk].name() << ", max = " << max(Yburnt[kk]).value() << ", min = " << min(Yburnt[kk]).value() << endl;

    }
    else
    {

        Yburnt.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "Yb" + Y[kk].name(),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                Y[kk]
            )
        );

        Info << "NO READ Yb" << Y[kk].name() << ", max = " << max(Yburnt[kk]).value() << ", min = " << min(Yburnt[kk]).value() << endl;


    }

}

PtrList<volScalarField> YOutputBurnt(Youtput.size());

forAll(YOutputBurnt, kk)
{

    IOobject Ytheader
    (
        "YOutputBurnt" + Youtput[kk].name(),
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ
    );

    // check if field exists and can be read
    if (Ytheader.typeHeaderOk<volScalarField>(true))
    {

        YOutputBurnt.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "YOutputBurnt" + Youtput[kk].name(),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh
            )
        );

        Info << "READ YOutputBurnt" << Youtput[kk].name() << ", max = " << max(YOutputBurnt[kk]).value() << ", min = " << min(YOutputBurnt[kk]).value() << endl;

    }
    else
    {

        YOutputBurnt.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "YOutputBurnt" + Youtput[kk].name(),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                Youtput[kk]
            )
        );

        Info << "NO READ YOutputBurnt" << Youtput[kk].name() << ", max = " << max(YOutputBurnt[kk]).value() << ", min = " << min(YOutputBurnt[kk]).value() << endl;


    }

}


Switch writeYOutputBurnt(combustionProperties.lookupOrDefault("writeYOutputBurnt", false));

if(!writeYOutputBurnt)
{
    forAll(Yburnt, ns)
    {
        Yburnt[ns].writeOpt() = IOobject::NO_WRITE;
    }
    forAll(YOutputBurnt, ns)
    {
        YOutputBurnt[ns].writeOpt() = IOobject::NO_WRITE;
    }
}

volScalarField rhob
(
    IOobject
    (
        "rhob",
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("rhobValue", dimDensity, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField Tb
(
    IOobject
    (
        "Tb",
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("TbValue", dimTemperature, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

#include "updaterhobTb.H"

