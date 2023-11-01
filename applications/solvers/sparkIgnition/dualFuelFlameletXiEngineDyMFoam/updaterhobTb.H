volScalarField one
(
    IOobject
    (
        "one",
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("rhobValue", dimless, 1.0),
    zeroGradientFvPatchScalarField::typeName
);

flamelets.updateComposition
(
    ZFuel1,
    ZFuel2,
    Yburnt,
    YOutputBurnt,
    Z,
    segZ2,
    one,
    segC2,
    Chi,
    Tu,
    p
 );

Info << "pre Tb internalField" << endl;

forAll(Tb, celli)
{
    gasMixtureProperties mixture = 0.0 * gasProperties[0];

    scalarField Yb(Y.size(), 0.0);
    forAll(Yb, kk)
    {
        Yb[kk] = Yburnt[kk][celli];
    }

    forAll(Yb, ns)
    {
        mixture += Yb[ns]*gasProperties[ns];
    }

    scalar hb = 0.0;

    if(normalizedC[celli] < 5e-2)
    {
        hb = h[celli];
    }
    else
    {
        hb = (h[celli] - (1.0 - normalizedC[celli])*hu[celli])/normalizedC[celli];
    }

    Tb[celli] = mixture.THa(hb, p[celli], 1000.0);
    rhob[celli] = mixture.rho(p[celli], Tb[celli]);

}

Tb.correctBoundaryConditions();
rhob.correctBoundaryConditions();

Info << "max Tb = " << max(Tb).value() << ", min Tb = " << min(Tb).value() << endl;
Info << "max rhob = " << max(rhob).value() << ", min rhob = " << min(rhob).value() << endl;
