

scalar deltaCRatio = 1e-3;
scalar minCAtDeltaRatio = 1;
scalar maxCAtDeltaRatio = 0;
scalar cAtMaxPDF = 0;
label cIndexAtMaxPDF;

scalar maxPDF = -GREAT;

if(isC2Max)
{
    cValuesAboveTol.setSize(2);
    cValuesAboveTol[0] = 0;
    cValuesAboveTol[1] = 1;
}
else
{


    scalar Nvec[17];
    scalar delta[16];

    Nvec[0] = 1e-12;
    Nvec[1] = 1e-11;
    Nvec[2] = 1e-10;
    Nvec[3] = 1e-9;
    Nvec[4] = 1e-8;
    Nvec[5] = 1e-7;
    Nvec[6] = 1e-6;
    Nvec[7] = 1e-5;
    Nvec[8] = 1e-4;
    Nvec[9] = 1e-3;
    Nvec[10] = 1e-2;
    Nvec[11] = 1e-1;
    Nvec[12] = 1.0-1e-1;
    Nvec[13] = 1.0-1e-2;
    Nvec[14] = 1.0-1e-3;
    Nvec[15] = 1.0-1e-4;
    Nvec[16] = 1.0-1e-5;

/*
    Nvec[0] = epsilonPdf;
    Nvec[1] = 1e-5;
    Nvec[2] = 1e-4;
    Nvec[3] = 1e-3;
    Nvec[4] = 1e-2;
    Nvec[5] = 1e-1;
    Nvec[6] = 1.0 - Nvec[5];
    Nvec[7] = 1.0 - Nvec[4];
    Nvec[8] = 1.0 - Nvec[3];
    Nvec[9] = 1.0 - Nvec[2];
    Nvec[10] = 1.0 - Nvec[1];
    Nvec[11] = 1.0 - Nvec[0];
*/
    if(epsilonPdf > Nvec[0])
    {
        FatalErrorIn("Epsilon is too high, epsilon =") << epsilonPdf << nl
                    << " it should be lower than " << Nvec[0] << abort(FatalError);
    }

    for(label ipdf = 0; ipdf < 16; ipdf++)
    {

//        scalar nIntervals = NPdf;
        scalar nIntervals = NPdfValuesForC[ic2i];

        if(Nvec[ipdf+1] == Nvec[12])
        {
            //nIntervals = MPdf;
            nIntervals = MPdfValuesForC[ic2i];
        }

        delta[ipdf] = (Nvec[ipdf+1]-Nvec[ipdf])/nIntervals;

    }

    scalar curCIndex = 1;

    cValuesAboveTol.setSize(curCIndex);
    cValuesAboveTol[0] = epsilonPdf;

    for(label i = 0; i < 16; i++)
    {

        scalar curDelta = delta[i];
        //label nIntervals = NPdf;
        label nIntervals = NPdfValuesForC[ic2i];

        if
        (
            (Nvec[i+1] > 0.9 - SMALL)
            &&
            (Nvec[i+1] < 0.9 + SMALL)

        )
        {
            //nIntervals = MPdf;
            nIntervals = MPdfValuesForC[ic2i];
        }

        for(label kk = 0; kk < nIntervals; kk++)
        {
            cValuesAboveTol.setSize(curCIndex+1);
            cValuesAboveTol[curCIndex] = cValuesAboveTol[curCIndex-1] + curDelta;

            curCIndex++;
        }

    }

}

scalar deltaZRatio = 1e-5;
scalar minZAtDeltaRatio = 1;
scalar maxZAtDeltaRatio = 0;
scalar zAtMaxPDF = 0;
scalar maxZPDF = -GREAT;
label zIndexAtMaxPDF;

label zAboveIndex = 0;

if(isZ2Max)
{
    zValuesAboveTol.setSize(2);
    zValuesAboveTol[0] = 0;
    zValuesAboveTol[1] = 1;
}
else
{

    scalar Nvec[17];
    scalar delta[16];

    Nvec[0] = 1e-12;
    Nvec[1] = 1e-11;
    Nvec[2] = 1e-10;
    Nvec[3] = 1e-9;
    Nvec[4] = 1e-8;
    Nvec[5] = 1e-7;
    Nvec[6] = 1e-6;
    Nvec[7] = 1e-5;
    Nvec[8] = 1e-4;
    Nvec[9] = 1e-3;
    Nvec[10] = 1e-2;
    Nvec[11] = 1e-1;
    Nvec[12] = 1.0-1e-1;
    Nvec[13] = 1.0-1e-2;
    Nvec[14] = 1.0-1e-3;
    Nvec[15] = 1.0-1e-4;
    Nvec[16] = 1.0-1e-5;

    if(epsilonPdf > Nvec[0])
    {
        FatalErrorIn("Epsilon is too high, epsilon =") << epsilonPdf << nl
                    << " it should be lower than " << Nvec[0] << abort(FatalError);
    }

    for(label ipdf = 0; ipdf < 16; ipdf++)
    {

        //scalar nIntervals = NPdf;
        label nIntervals = NPdfValuesForZ[iz2i];

        if(Nvec[ipdf+1] == Nvec[12])
        {
            //nIntervals = MPdf;
            nIntervals = MPdfValuesForZ[iz2i];
        }

        delta[ipdf] = (Nvec[ipdf+1]-Nvec[ipdf])/nIntervals;

    }

    scalar curZIndex = 1;

    zValuesAboveTol.setSize(curZIndex);
    zValuesAboveTol[0] = epsilonPdf;

    for(label i = 0; i < 16; i++)
    {

        scalar curDelta = delta[i];
        //label nIntervals = NPdf;
        label nIntervals = NPdfValuesForZ[iz2i];

        if
        (
            (Nvec[i+1] > 0.9 - SMALL)
            &&
            (Nvec[i+1] < 0.9 + SMALL)

        )
        {
            //nIntervals = MPdf;
            nIntervals = MPdfValuesForZ[iz2i];
        }

        for(label kk = 0; kk < nIntervals; kk++)
        {
            zValuesAboveTol.setSize(curZIndex+1);
            zValuesAboveTol[curZIndex] = zValuesAboveTol[curZIndex-1] + curDelta;

            curZIndex++;
        }

    }

}

scalar cStart = min(minCAtDeltaRatio, maxCAtDeltaRatio);
scalar cStop = max(minCAtDeltaRatio, maxCAtDeltaRatio);

if(cIndexAtMaxPDF <= 1)
{
    cStart = 0;
}

scalar zStart = min(minZAtDeltaRatio, maxZAtDeltaRatio);
scalar zStop = max(minZAtDeltaRatio, maxZAtDeltaRatio);

if(zIndexAtMaxPDF <= 1)
{
    zStart = 0;
}

scalar deltaLocalZ = mag(zStop - zStart)/(scalar(interpolationZSize) - 1);
scalar deltaLocalC = mag(cStop - cStart)/(scalar(interpolationCSize) - 1);

forAll(localZValues, lzi)
{
    localZValues[lzi] = zStart + scalar(lzi) * deltaLocalZ;
}

forAll(localCValues, lci)
{
    localCValues[lci] = cStart + scalar(lci) * deltaLocalC;
}

//Info << "zValuesAboveTol = " << nl << zValuesAboveTol << endl;

pdfValuesZ.setSize(zValuesAboveTol.size(), 0);
pdfValuesC.setSize(cValuesAboveTol.size(), 0);

forAll(cValuesAboveTol, cvi)
{
    pdfValuesC[cvi] = pdf(alphaC, betaC, cValuesAboveTol[cvi]);
}

forAll(zValuesAboveTol, zvi)
{
    pdfValuesZ[zvi] = pdf(alphaZ, betaZ, zValuesAboveTol[zvi]);
}

scalar maxPDFZ = max(pdfValuesZ);
scalar maxPDFC = max(pdfValuesC);

scalarField zpdfValuesZC(pdfValuesZ.size());
scalarField cpdfValuesZC(pdfValuesC.size());

scalarField zValuesZC(pdfValuesZ.size());
scalarField cValuesZC(pdfValuesC.size());

scalar pdfTol = 1e-4;

if
(
    curC2 > SMALL
    &&
    curZ2 > SMALL
)
{

    label zZCSize = 0;

    forAll(pdfValuesZ, zvi)
    {
        if
        (
            zvi == 0
            ||
            zvi == pdfValuesZ.size()-1
            ||
            pdfValuesZ[zvi] > pdfTol * maxPDFZ
        )
        {
            zValuesZC[zZCSize] = zValuesAboveTol[zvi];
            zpdfValuesZC[zZCSize] = pdfValuesZ[zvi];
            zZCSize++;
        }
    }

    zValuesZC.setSize(zZCSize);
    zpdfValuesZC.setSize(zZCSize);

    label cZCSize = 0;

    forAll(pdfValuesC, cvi)
    {
        if
        (
            cvi == 0
            ||
            cvi == pdfValuesC.size()-1
            ||
            pdfValuesZ[cvi] > pdfTol * maxPDFC
        )
        {
            cValuesZC[cZCSize] = cValuesAboveTol[cvi];
            cpdfValuesZC[cZCSize] = pdfValuesC[cvi];
            cZCSize++;
        }
    }

    cValuesZC.setSize(cZCSize);
    cpdfValuesZC.setSize(cZCSize);

}
