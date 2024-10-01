
flamelets.setSize(nTotalFlamelets);

for(label i = nFlamelets; i < nTotalFlamelets; i++)
{

    flamelets.set
    (
        i,
        new autoPtr<flameletCombustionModelType>
        (
            flameletCombustionModelType::New
            (
//                "flameletRegion"+Foam::name(i),
                mesh,
                pAv,
                dpdtAv,
                i,
                sdr[i],
                fLibrary
            )
        )
    );
}

#ifndef _overlapRIF

autoPtr<flameletInteractionModel> interaction
(
    flameletInteractionModel::New(chemistry, flamelets, Fi, rho, Z, Z2, stoichiometricMixtureFraction)
);

scalarField ChiStOutput(nTotalFlamelets, 0);
boolList activeFlamelets(nTotalFlamelets, false);


boolList mergedFlamelets(nTotalFlamelets, false);

PtrList<volScalarField> Ytemp(Y.size());
forAll(Ytemp, ns)
{
    Ytemp.set
    (
        ns,
        new volScalarField(Y[ns].name()+"temp",Y[ns])
    );
    volScalarField::Internal& ytif = Ytemp[ns];
    scalarField& ytifVals = ytif;
    ytifVals = 0.0;
    Ytemp[ns].correctBoundaryConditions();
}

scalarField flameletAge(nTotalFlamelets, 0);

scalar minFlameletAge(1e-5);

if(chemistry.found("minFlameletAge"))
{
    minFlameletAge = readScalar(chemistry.lookup("minFlameletAge"));
}

Switch freezeSDR(false);

if(chemistry.found("freezeSDR"))
{
    freezeSDR = Switch(chemistry.lookup("freezeSDR"));
}

#endif


