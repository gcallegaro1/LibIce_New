magGradRho = mag(fvc::grad(rho));

Zav << runTime.timeName() << "\t" << fvc::domainIntegrate(rho*Z).value() << endl;
SPDFZav << runTime.timeName() << "\t" << fvc::domainIntegrate(rho*SPDFZMean).value() << endl;


/*
if(Pstream::master())
{

    sumDichotomic << runTime.timeName() << "\t" << sum(dichotomicSum) << endl;
    sumDichotomicX << runTime.timeName() << "\t" << sum(dichotomicSumX) << endl;
    sumDichotomicY << runTime.timeName() << "\t" << sum(dichotomicSumY) << endl;
    sumDichotomicZ << runTime.timeName() << "\t" << sum(dichotomicSumZ) << endl;

    dichotomicMeanX << runTime.timeName() << "\t" << sum(dichotomicSumX)/scalar(nStochasticFields) << endl;
    dichotomicMeanY << runTime.timeName() << "\t" << sum(dichotomicSumY)/scalar(nStochasticFields) << endl;
    dichotomicMeanZ << runTime.timeName() << "\t" << sum(dichotomicSumZ)/scalar(nStochasticFields) << endl;

    scalar varX = 0;
    scalar varY = 0;
    scalar varZ = 0;

    for(label kk = 0; kk < nStochasticFields; kk++)
    {
        varX += sqr(sum(dichotomicSumX)/scalar(nStochasticFields) - dichotomicSumX[kk]);
        varY += sqr(sum(dichotomicSumY)/scalar(nStochasticFields) - dichotomicSumY[kk]);
        varZ += sqr(sum(dichotomicSumZ)/scalar(nStochasticFields) - dichotomicSumZ[kk]);
    }

    varX /= scalar(nStochasticFields);
    varY /= scalar(nStochasticFields);
    varZ /= scalar(nStochasticFields);

    dichotomicVarX << runTime.timeName() << "\t" << varX << endl;
    dichotomicVarY << runTime.timeName() << "\t" << varY << endl;
    dichotomicVarZ << runTime.timeName() << "\t" << varZ << endl;
//    iterOut << runTime.timeName() << "\t" << nIterCFD << endl;

}
*/


maxSPDFZ2av << runTime.timeName() << "\t" << max(SPDFZ2).value() << endl;
maxZ2av << runTime.timeName() << "\t" << max(Z2).value() << endl;

maxSPDFC << runTime.timeName();

for(label nf = 0; nf < nStochasticFields; nf++)
{
    maxSPDFC << "\t" << max(SPDFnormalizedC[nf]).value() ;
}

maxSPDFC << endl;

maxSPDFTOut << runTime.timeName();

for(label nf = 0; nf < nStochasticFields; nf++)
{
    maxSPDFTOut << "\t" << max(SPDFT[nf]).value() ;
}

maxSPDFTOut << endl;


PtrList<scalarField> spdfMass1(nStochasticFields);

forAll(spdfMass1, nf)
{
    spdfMass1.set
    (
        nf,
        new scalarField(Y.size(), 0.0)
    );
}


forAll(spdfMass1, nf)
{
    forAll(spdfMass1[nf], ns)
    {
        spdfMass1[nf][ns] =
                        fvc::domainIntegrate(rho*SPDFY[nf][ns]).value()
                        #ifdef _withSpray
                        -
                        fvc::domainIntegrate
                        (
                            parcels.Srho(ns)
                        ).value()*runTime.deltaTValue()
                        #endif
                        ;
    }
}

scalarField spdfRoHR(nStochasticFields,0.0);

forAll(spdfMass0, nf)
{
    forAll(spdfMass0[nf], ns)
    {
        spdfRoHR[nf] +=  (spdfMass0[nf][ns] - spdfMass1[nf][ns])*gasProperties[ns].Hf()/runTime.deltaTValue();
    }
}
spdfRoHR *= nSectors;



spdfRoHROut << runTime.timeName();

for(label nf = 0; nf < nStochasticFields; nf++)
{
    spdfRoHROut << "\t" << (spdfRoHR[nf]) ;
}

spdfRoHROut << endl;
