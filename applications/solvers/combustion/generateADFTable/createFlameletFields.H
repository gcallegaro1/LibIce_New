volScalarField c
(
    IOobject
    (
        "c",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("c", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);


PtrList<scalarField> maxC0(zInterval.size());
forAll(maxC0, kk)
{
    maxC0.set
    (
        kk,
        new scalarField(z2Interval.size(), -GREAT)
    );
}


