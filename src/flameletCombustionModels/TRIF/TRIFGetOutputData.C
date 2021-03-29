/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "TRIF.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "zeroGradientFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


namespace Foam
{
namespace regionModels
{
namespace flameletCombustionModels
{

void TRIF::getOutputSpecies
(
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& alphaField,
    const volScalarField& betaField,
    PtrList<volScalarField>& YoutputCFD,
    const wordList& outputNames
)
{

    PtrList<volScalarField> YoutputRIF(outputNames.size());

    label nProc = Pstream::nProcs();
    labelList curSize(nProc, 0);

    label globalZMeshSize = T_.size();

    label localZMeshSize = T_.size();
    curSize[Pstream::myProcNo()] = localZMeshSize;

    forAll(curSize, kk)
    {
        reduce(curSize[kk], sumOp<label>());
    }

    reduce(globalZMeshSize, sumOp<scalar>());

    PtrList<scalarField> YOutputPar(Youtput_.size());

    forAll(YOutputPar, kk)
    {
        YOutputPar.set
        (
            kk,
            new scalarField(globalZMeshSize, 0.0)
        );
    }

    scalarField Zpar(globalZMeshSize, 0.0);
    scalarField volPar(globalZMeshSize, 0.0);
    scalarField rhoPar(globalZMeshSize, 0.0);

    label curProc = Pstream::myProcNo();

    label startLabel = 0;


    for(label j = 1; j <= curProc; j++)
    {
        startLabel += curSize[j-1];
    }


    label endLabel = startLabel + curSize[curProc];

    label curCellZ = 0;

    for(label j = startLabel; j < endLabel; j++)
    {
        Zpar[j] = regionMesh().C()[curCellZ].x();
        volPar[j] = regionMesh().V()[curCellZ];

        rhoPar[j] = rho_[curCellZ];

        forAll(YOutputPar, kk)
        {
            scalarField& Ypari = YOutputPar[kk];
            Ypari[j] = Youtput_[kk][curCellZ];
        }

        curCellZ++;
    }

    reduce(Zpar, sumOp<scalarField>());
    reduce(rhoPar, sumOp<scalarField>());
    reduce(volPar, sumOp<scalarField>());

    forAll(YOutputPar, kk)
    {
        reduce(YOutputPar[kk], sumOp<scalarField>());
    }

    forAll(YOutputPar, kk)
    {
        Info << "max " << outputNames[kk] << " = " << max(YOutputPar[kk]) << endl;
    }

    SortableList<scalar> Zsort(Zpar);

    Info << "Updating chemical composition" << endl;

    label nPdf = 0;
    label nInside = 0;
    label nNotMass = 0;
    label nWithPdfProblems = 0;
    label nAlphaOrBeta = 0;
    scalar maxPDFremoved = -GREAT;
    scalar maxZremoved = -GREAT;
    scalar maxZinPDF = -GREAT;


    forAll(Z, CFDcelli)
    {
        // Calculate reaction rate for each cell in the CFD domain

        const scalar& Zi = Z[CFDcelli];

        const scalar Z2i = Z2[CFDcelli];

        scalar alpha = alphaField[CFDcelli];

        scalar beta = betaField[CFDcelli];

        if
        (
            (alpha > SMALL)
            &&
            (beta > SMALL)
            &&
            (alpha < maxAlpha_)
            &&
            (beta < maxBeta_)
            &&
            Zi > minZ_
            &&
            !deltaPDF_
        )
        {

            scalar estZ = 0.0;

            nInside++;

            scalar pdfIntegral = 0.0;

            label inertIndex = 0;

            scalar inertPrePDF = 0.0;

            scalar Yt = 0;

            forAll(YoutputCFD, ns)
            {
                YoutputCFD[ns][CFDcelli] = 0.0;
            }

            forAll(rhoPar, RIFcelli)
            {

                scalar zi = Zpar[RIFcelli];

                scalar pdfValue = pdf(alpha, beta, zi);

                scalar dZ = pdfValue * volPar[RIFcelli];;

                pdfIntegral += dZ;

                estZ += zi *  dZ;

                forAll(YOutputPar, ns)
                {
                    YoutputCFD[ns][CFDcelli] += YOutputPar[ns][RIFcelli] * dZ;
                }

            }

            bool success = true;

            scalar invPdfIntegral = 1.0/(pdfIntegral+VSMALL);

            estZ = estZ * invPdfIntegral;

            if
            (
                mag(estZ - Zi)/Zi > .1
                ||
                pdfIntegral < VSMALL
            )
            {

                nWithPdfProblems++;

                label curLabel = getClosestIndex(Zi, Zsort);

                Switch useClosest = false;

                if(!useClosest)
                {

                    scalar f1 = 0;
                    scalar f2 = 0;
                    label ZcloseLabel = -1;
                    label ZneighbourLabel = -1;
                    weigthingFactorsForInterpolation(f1, f2, ZcloseLabel, ZneighbourLabel, curLabel, Zi, Zsort, Zpar);

                    for(label ns = 0; ns < YoutputCFD.size(); ns++)
                    {
                        YoutputCFD[ns][CFDcelli] = f2*YOutputPar[ns][ZcloseLabel]+f1*YOutputPar[ns][ZneighbourLabel];
                    }

                }
                else
                {

                    for(label ns = 0; ns < YoutputCFD.size(); ns++)
                    {
                        YoutputCFD[ns][CFDcelli] = YOutputPar[ns][Zsort.indices()[curLabel]];
                    }

                }

            }
            else
            {
                nPdf++;

                forAll(YOutputPar, ns)
                {
                    YoutputCFD[ns][CFDcelli] *= invPdfIntegral;
                }

            }

            if(!success)
            {

                label curLabel = getClosestIndex(Zi, Zsort);

                Switch useClosest = false;

                if(!useClosest)
                {

                    scalar f1 = 0;
                    scalar f2 = 0;
                    label ZcloseLabel = -1;
                    label ZneighbourLabel = -1;
                    weigthingFactorsForInterpolation(f1, f2, ZcloseLabel, ZneighbourLabel, curLabel, Zi, Zsort, Zpar);

                    for(label ns = 0; ns < YoutputCFD.size(); ns++)
                    {
                        YoutputCFD[ns][CFDcelli] = f2*YOutputPar[ns][ZcloseLabel]+f1*YOutputPar[ns][ZneighbourLabel];
                    }

                }
                else
                {

                    for(label ns = 0; ns < YoutputCFD.size(); ns++)
                    {
                        YoutputCFD[ns][CFDcelli] = YOutputPar[ns][Zsort.indices()[curLabel]];
                    }

                }


            }


        }
        else
        {

            // just for now. Use volPointInterpolation in the very near future... for a
            // correct evaluation of the species mass fraction also when combustion is
            // terminated.

            for(label ns = 0; ns < YoutputCFD.size(); ns++)
            {
                label curLabel = getClosestIndex(Zi, Zsort);

                Switch useClosest = false;

                if(!useClosest)
                {

                    scalar f1 = 0;
                    scalar f2 = 0;
                    label ZcloseLabel = -1;
                    label ZneighbourLabel = -1;
                    weigthingFactorsForInterpolation(f1, f2, ZcloseLabel, ZneighbourLabel, curLabel, Zi, Zsort, Zpar);

                    for(label ns = 0; ns < YoutputCFD.size(); ns++)
                    {
                        YoutputCFD[ns][CFDcelli] = f2*YOutputPar[ns][ZcloseLabel]+f1*YOutputPar[ns][ZneighbourLabel];
                    }

                }
                else
                {

                    for(label ns = 0; ns < YoutputCFD.size(); ns++)
                    {
                        YoutputCFD[ns][CFDcelli] = YOutputPar[ns][Zsort.indices()[curLabel]];
                    }

                }


            }

        }

    }

}


void TRIF::getOutputSpeciesParallel
(
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& alphaField,
    const volScalarField& betaField,
    PtrList<volScalarField>& YoutputCFD,
    const wordList& outputNames
)
{

    PtrList<volScalarField> YoutputRIF(outputNames.size());


    label nProc = Pstream::nProcs();
    labelList curSize(nProc, 0);

    label globalZMeshSize = T_.size();

    label localZMeshSize = T_.size();
    curSize[Pstream::myProcNo()] = localZMeshSize;

    forAll(curSize, kk)
    {
        reduce(curSize[kk], sumOp<label>());
    }

    reduce(globalZMeshSize, sumOp<scalar>());

    PtrList<scalarField> YOutputPar(Youtput_.size());

    forAll(YOutputPar, kk)
    {
        YOutputPar.set
        (
            kk,
            new scalarField(globalZMeshSize, 0.0)
        );
    }

    scalarField Zpar(globalZMeshSize, 0.0);
    scalarField volPar(globalZMeshSize, 0.0);
    scalarField rhoPar(globalZMeshSize, 0.0);

    label curProc = Pstream::myProcNo();

    label startLabel = 0;


    for(label j = 1; j <= curProc; j++)
    {
        startLabel += curSize[j-1];
    }


    label endLabel = startLabel + curSize[curProc];

    label curCellZ = 0;

    for(label j = startLabel; j < endLabel; j++)
    {
        Zpar[j] = regionMesh().C()[curCellZ].x();
        volPar[j] = regionMesh().V()[curCellZ];

        rhoPar[j] = rho_[curCellZ];

        forAll(YOutputPar, kk)
        {
            scalarField& Ypari = YOutputPar[kk];
            Ypari[j] = Youtput_[kk][curCellZ];
        }

        curCellZ++;
    }

    reduce(Zpar, sumOp<scalarField>());
    reduce(rhoPar, sumOp<scalarField>());
    reduce(volPar, sumOp<scalarField>());

    forAll(YOutputPar, kk)
    {
        reduce(YOutputPar[kk], sumOp<scalarField>());
    }

    forAll(YOutputPar, kk)
    {
        Info << "max " << outputNames[kk] << " = " << max(YOutputPar[kk]) << endl;
    }


    SortableList<scalar> Zsort(Zpar);

    Info << "Updating chemical composition" << endl;

    label nPdf = 0;
    label nInside = 0;
    label nNotMass = 0;
    label nWithPdfProblems = 0;
    label nAlphaOrBeta = 0;
    scalar maxPDFremoved = -GREAT;
    scalar maxZremoved = -GREAT;
    scalar maxZinPDF = -GREAT;


    forAll(Z, CFDcelli)
    {
        // Calculate reaction rate for each cell in the CFD domain

        const scalar& Zi = Z[CFDcelli];

        const scalar Z2i = Z2[CFDcelli];

        scalar alpha = alphaField[CFDcelli];

        scalar beta = betaField[CFDcelli];

        if
        (
            (alpha > SMALL)
            &&
            (beta > SMALL)
            &&
            (alpha < maxAlpha_)
            &&
            (beta < maxBeta_)
            &&
            Zi > minZ_
            &&
            !deltaPDF_
        )
        {

            scalar estZ = 0.0;

            nInside++;

            scalar pdfIntegral = 0.0;

            label inertIndex = 0;

            scalar inertPrePDF = 0.0;

            scalar Yt = 0;

            forAll(YoutputCFD, ns)
            {
                YoutputCFD[ns][CFDcelli] = 0.0;
            }

            forAll(rhoPar, RIFcelli)
            {

                scalar zi = Zpar[RIFcelli];

                scalar pdfValue = pdf(alpha, beta, zi);

                scalar dZ = pdfValue * volPar[RIFcelli];;

                pdfIntegral += dZ;

                estZ += zi *  dZ;

                forAll(YOutputPar, ns)
                {
                    YoutputCFD[ns][CFDcelli] += YOutputPar[ns][RIFcelli] * dZ;
                }

            }

            bool success = true;

            scalar invPdfIntegral = 1.0/(pdfIntegral+VSMALL);

            estZ = estZ * invPdfIntegral;

            if
            (
                mag(estZ - Zi)/Zi > .1
                ||
                pdfIntegral < VSMALL
            )
            {

                nWithPdfProblems++;

                label curLabel = getClosestIndex(Zi, Zsort);

                Switch useClosest = false;

                if(!useClosest)
                {

                    scalar f1 = 0;
                    scalar f2 = 0;
                    label ZcloseLabel = -1;
                    label ZneighbourLabel = -1;
                    weigthingFactorsForInterpolation(f1, f2, ZcloseLabel, ZneighbourLabel, curLabel, Zi, Zsort, Zpar);

                    for(label ns = 0; ns < YoutputCFD.size(); ns++)
                    {
                        YoutputCFD[ns][CFDcelli] = f2*YOutputPar[ns][ZcloseLabel]+f1*YOutputPar[ns][ZneighbourLabel];
                    }

                }
                else
                {

                    for(label ns = 0; ns < YoutputCFD.size(); ns++)
                    {
                        YoutputCFD[ns][CFDcelli] = YOutputPar[ns][Zsort.indices()[curLabel]];
                    }

                }

            }
            else
            {
                nPdf++;

                forAll(YOutputPar, ns)
                {
                    YoutputCFD[ns][CFDcelli] *= invPdfIntegral;
                }

            }

            if(!success)
            {

                label curLabel = getClosestIndex(Zi, Zsort);

                Switch useClosest = false;

                if(!useClosest)
                {

                    scalar f1 = 0;
                    scalar f2 = 0;
                    label ZcloseLabel = -1;
                    label ZneighbourLabel = -1;
                    weigthingFactorsForInterpolation(f1, f2, ZcloseLabel, ZneighbourLabel, curLabel, Zi, Zsort, Zpar);

                    for(label ns = 0; ns < YoutputCFD.size(); ns++)
                    {
                        YoutputCFD[ns][CFDcelli] = f2*YOutputPar[ns][ZcloseLabel]+f1*YOutputPar[ns][ZneighbourLabel];
                    }

                }
                else
                {

                    for(label ns = 0; ns < YoutputCFD.size(); ns++)
                    {
                        YoutputCFD[ns][CFDcelli] = YOutputPar[ns][Zsort.indices()[curLabel]];
                    }

                }


            }


        }
        else
        {

            // just for now. Use volPointInterpolation in the very near future... for a
            // correct evaluation of the species mass fraction also when combustion is
            // terminated.

            for(label ns = 0; ns < YoutputCFD.size(); ns++)
            {
                label curLabel = getClosestIndex(Zi, Zsort);

                Switch useClosest = false;

                if(!useClosest)
                {

                    scalar f1 = 0;
                    scalar f2 = 0;
                    label ZcloseLabel = -1;
                    label ZneighbourLabel = -1;
                    weigthingFactorsForInterpolation(f1, f2, ZcloseLabel, ZneighbourLabel, curLabel, Zi, Zsort, Zpar);

                    for(label ns = 0; ns < YoutputCFD.size(); ns++)
                    {
                        YoutputCFD[ns][CFDcelli] = f2*YOutputPar[ns][ZcloseLabel]+f1*YOutputPar[ns][ZneighbourLabel];
                    }

                }
                else
                {

                    for(label ns = 0; ns < YoutputCFD.size(); ns++)
                    {
                        YoutputCFD[ns][CFDcelli] = YOutputPar[ns][Zsort.indices()[curLabel]];
                    }

                }


            }

        }

    }

}


void TRIF::NOxReactionRate
(
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& alphaField,
    const volScalarField& betaField,
    volScalarField& RRNOCFD,
    volScalarField& RRNO2CFD,
    volScalarField& RRN2OCFD
) const
{

    label nPdf = 0;
    label nInside = 0;
    label nNotMass = 0;
    label nWithPdfProblems = 0;
    label nAlphaOrBeta = 0;
    scalar maxPDFremoved = -GREAT;
    scalar maxZremoved = -GREAT;
    scalar maxZinPDF = -GREAT;

    forAll(Z, CFDcelli)
    {
        // Calculate reaction rate for each cell in the CFD domain

        const scalar& Zi = Z[CFDcelli];

        const scalar Z2i = Z2[CFDcelli];

        scalar alpha = alphaField[CFDcelli];

        scalar beta = betaField[CFDcelli];


        if
        (
            (alpha > SMALL)
            &&
            (beta > SMALL)
            &&
            Zi > minZ_
            &&
            (alpha < 499.0)
            &&
            (beta < 499.0)
        )
        {

            scalar estZ = 0.0;

            nInside++;

            scalar pdfIntegral = 0.0;

            label inertIndex = 0;

            scalar inertPrePDF = 0.0;


            forAll(rho_, RIFcelli)
            {

                scalar zi = regionMesh().cellCentres()[RIFcelli].x();

                scalar pdfValue = pdf(alpha, beta, zi);

                pdfIntegral += pdfValue * regionMesh().V()[RIFcelli];

                estZ += zi *  pdfValue * regionMesh().V()[RIFcelli];

                RRNOCFD[CFDcelli] += pdfValue * RRNO_[RIFcelli] * regionMesh().V()[RIFcelli];

            }

            bool success = true;

            reduce(estZ, sumOp<scalar>());
            reduce(pdfIntegral, sumOp<scalar>());

            estZ = estZ/(pdfIntegral+VSMALL);

            if
            (
                mag(estZ - Zi)/Zi > .1
                ||
                pdfIntegral < VSMALL
            )
            {

            // do nothing

            }
            else
            {
                nPdf++;

                RRNOCFD[CFDcelli] /= (pdfIntegral+VSMALL);

            }

            if(!success)
            {

                // do nothing

            }


        }
        else
        {
            // do nothing
        }

    }

}



void TRIF::NOxReactionRateParallel
(
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& alphaField,
    const volScalarField& betaField,
    volScalarField& RRNOCFD,
    volScalarField& RRNO2CFD,
    volScalarField& RRN2OCFD
) const
{

    label nProc = Pstream::nProcs();
    labelList curSize(nProc, 0);

    label globalZMeshSize = T_.size();

    label localZMeshSize = T_.size();
    curSize[Pstream::myProcNo()] = localZMeshSize;

    forAll(curSize, kk)
    {
        reduce(curSize[kk], sumOp<label>());
    }

    reduce(globalZMeshSize, sumOp<scalar>());

    scalarField RRNOPar(globalZMeshSize, 0.0);

    scalarField Zpar(globalZMeshSize, 0.0);
    scalarField volPar(globalZMeshSize, 0.0);
    scalarField rhoPar(globalZMeshSize, 0.0);

    label curProc = Pstream::myProcNo();

    label startLabel = 0;

    for(label j = 1; j <= curProc; j++)
    {
        startLabel += curSize[j-1];
    }


    label endLabel = startLabel + curSize[curProc];

    label curCellZ = 0;

    for(label j = startLabel; j < endLabel; j++)
    {
        Zpar[j] = regionMesh().C()[curCellZ].x();
        volPar[j] = regionMesh().V()[curCellZ];

        rhoPar[j] = rho_[curCellZ];
        RRNOPar[j] = RRNO_[curCellZ];

        curCellZ++;
    }

    reduce(Zpar, sumOp<scalarField>());
    reduce(rhoPar, sumOp<scalarField>());
    reduce(volPar, sumOp<scalarField>());
    reduce(RRNOPar, sumOp<scalarField>());

    SortableList<scalar> Zsort(Zpar);

    Info << "Updating chemical composition" << endl;

    label nPdf = 0;
    label nInside = 0;
    label nNotMass = 0;
    label nWithPdfProblems = 0;
    label nAlphaOrBeta = 0;
    scalar maxPDFremoved = -GREAT;
    scalar maxZremoved = -GREAT;
    scalar maxZinPDF = -GREAT;


    forAll(Z, CFDcelli)
    {
        // Calculate reaction rate for each cell in the CFD domain

        const scalar& Zi = Z[CFDcelli];

        const scalar Z2i = Z2[CFDcelli];

        scalar alpha = alphaField[CFDcelli];

        scalar beta = betaField[CFDcelli];

        if
        (
            (alpha > SMALL)
            &&
            (beta > SMALL)
            &&
            Zi > minZ_
            &&
            (alpha < 499.0)
            &&
            (beta < 499.0)
        )
        {

            scalar estZ = 0.0;

            nInside++;

            scalar pdfIntegral = 0.0;

            label inertIndex = 0;

            scalar inertPrePDF = 0.0;

            scalar Yt = 0;

            forAll(rhoPar, RIFcelli)
            {

                scalar zi = Zpar[RIFcelli];

                scalar pdfValue = pdf(alpha, beta, zi);

                scalar dZ = pdfValue * volPar[RIFcelli];;

                pdfIntegral += dZ;

                estZ += zi *  dZ;

                RRNOCFD[CFDcelli] += RRNOPar[RIFcelli] * dZ;


            }

            bool success = true;

            scalar invPdfIntegral = 1.0/(pdfIntegral+VSMALL);

            estZ = estZ * invPdfIntegral;

            if
            (
                mag(estZ - Zi)/Zi > .1
                ||
                pdfIntegral < VSMALL
            )
            {

                nWithPdfProblems++;

/*
                label lastLabel = -1;
                label curLabel = Zsort.size()/2;
                label back = 0;
                label front = Zsort.size() - 1;

                do
                {
                    if(Zi > Zsort[curLabel])
                    {
                        back = curLabel;
                        lastLabel = curLabel;
                        curLabel = 0.5 * (back + front);
                    }
                    else
                    {
                        front = curLabel;
                        lastLabel = curLabel;
                        curLabel = 0.5 * (back + front);
                    }
                }while(curLabel != lastLabel);
*/
                label curLabel = getClosestIndex(Zi, Zsort);

                Switch useClosest = false;

                if(!useClosest)
                {

                    scalar f1 = 0;
                    scalar f2 = 0;
                    label ZcloseLabel = -1;
                    label ZneighbourLabel = -1;
                    weigthingFactorsForInterpolation(f1, f2, ZcloseLabel, ZneighbourLabel, curLabel, Zi, Zsort, Zpar);

                    RRNOCFD[CFDcelli] = f2*RRNOPar[ZcloseLabel]+f1*RRNOPar[ZneighbourLabel];

                }
                else
                {
                    RRNOCFD[CFDcelli] = RRNOPar[Zsort.indices()[curLabel]];
                }

            }
            else
            {
                nPdf++;

                RRNOCFD[CFDcelli] *= invPdfIntegral;

            }

            if(!success)
            {


                label curLabel = getClosestIndex(Zi, Zsort);

                Switch useClosest = false;

                if(!useClosest)
                {

                    scalar f1 = 0;
                    scalar f2 = 0;
                    label ZcloseLabel = -1;
                    label ZneighbourLabel = -1;
                    weigthingFactorsForInterpolation(f1, f2, ZcloseLabel, ZneighbourLabel, curLabel, Zi, Zsort, Zpar);
                    RRNOCFD[CFDcelli] = f2*RRNOPar[ZcloseLabel]+f1*RRNOPar[ZneighbourLabel];

                }
                else
                {
                    RRNOCFD[CFDcelli] = RRNOPar[Zsort.indices()[curLabel]];
                }
            }
        }
        else
        {

            // just for now. Use volPointInterpolation in the very near future... for a
            // correct evaluation of the species mass fraction also when combustion is
            // terminated.

            {

                label curLabel = getClosestIndex(Zi, Zsort);

                Switch useClosest = false;

                if(!useClosest)
                {

                    scalar f1 = 0;
                    scalar f2 = 0;
                    label ZcloseLabel = -1;
                    label ZneighbourLabel = -1;
                    weigthingFactorsForInterpolation(f1, f2, ZcloseLabel, ZneighbourLabel, curLabel, Zi, Zsort, Zpar);
                    RRNOCFD[CFDcelli] = f2*RRNOPar[ZcloseLabel]+f1*RRNOPar[ZneighbourLabel];

                }
                else
                {
                    RRNOCFD[CFDcelli] = RRNOPar[Zsort.indices()[curLabel]];
                }

            }

        }

    }


}

void TRIF::computeSootReactionRates
(
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& alphaField,
    const volScalarField& betaField,
    volScalarField& sootRR,
    volScalarField& rhosFvRR,
    volScalarField& cNpRR
) const
{

    notImplemented
    (
        "TRIF::"
        "computeSootReactionRates("
        "const volScalarField& sootRR,"
        "const volScalarField& rhosFvRR,"
        "const volScalarField& cNpRR"
        ") const"
    );


}

void TRIF::computeSootReactionRatesParallel
(
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& alphaField,
    const volScalarField& betaField,
    volScalarField& sootRRCFD,
    volScalarField& rhosFvRRCFD,
    volScalarField& cNpRRCFD
) const
{

    label nProc = Pstream::nProcs();
    labelList curSize(nProc, 0);

    label globalZMeshSize = T_.size();

    label localZMeshSize = T_.size();
    curSize[Pstream::myProcNo()] = localZMeshSize;

    forAll(curSize, kk)
    {
        reduce(curSize[kk], sumOp<label>());
    }

    reduce(globalZMeshSize, sumOp<scalar>());

    scalarField sootRRPar(globalZMeshSize, 0.0);
    scalarField rhosFvRRPar(globalZMeshSize, 0.0);
    scalarField cNpRRPar(globalZMeshSize, 0.0);

    scalarField Zpar(globalZMeshSize, 0.0);
    scalarField volPar(globalZMeshSize, 0.0);

    scalarField rhoPar(globalZMeshSize, 0.0);

    label curProc = Pstream::myProcNo();

    label startLabel = 0;

    for(label j = 1; j <= curProc; j++)
    {
        startLabel += curSize[j-1];
    }


    label endLabel = startLabel + curSize[curProc];

    label curCellZ = 0;

    for(label j = startLabel; j < endLabel; j++)
    {

        Zpar[j] = regionMesh().C()[curCellZ].x();
        volPar[j] = regionMesh().V()[curCellZ];

        rhoPar[j] = rho_[curCellZ];

        sootRRPar[j] = RIFSoot_->flameletSootRR()[curCellZ];
        rhosFvRRPar[j] = RIFSoot_->flameletRhosFvRR()[curCellZ];
        cNpRRPar[j] = RIFSoot_->flameletCNpRR()[curCellZ];

        curCellZ++;
    }

    reduce(Zpar, sumOp<scalarField>());
    reduce(rhoPar, sumOp<scalarField>());
    reduce(volPar, sumOp<scalarField>());

    reduce(sootRRPar, sumOp<scalarField>());
    reduce(rhosFvRRPar, sumOp<scalarField>());
    reduce(cNpRRPar, sumOp<scalarField>());

    SortableList<scalar> Zsort(Zpar);

    Info << "Updating chemical composition" << endl;

    label nPdf = 0;
    label nInside = 0;
    label nNotMass = 0;
    label nWithPdfProblems = 0;
    label nAlphaOrBeta = 0;
    scalar maxPDFremoved = -GREAT;
    scalar maxZremoved = -GREAT;
    scalar maxZinPDF = -GREAT;


    forAll(Z, CFDcelli)
    {
        // Calculate reaction rate for each cell in the CFD domain

        const scalar& Zi = Z[CFDcelli];

        const scalar Z2i = Z2[CFDcelli];

        scalar alpha = alphaField[CFDcelli];

        scalar beta = betaField[CFDcelli];

        if
        (
            (alpha > SMALL)
            &&
            (beta > SMALL)
            &&
            Zi > minZ_
            &&
            (alpha < 499.0)
            &&
            (beta < 499.0)
        )
        {

            scalar estZ = 0.0;

            nInside++;

            scalar pdfIntegral = 0.0;

            label inertIndex = 0;

            scalar inertPrePDF = 0.0;

            scalar Yt = 0;

            forAll(rhoPar, RIFcelli)
            {

                scalar zi = Zpar[RIFcelli];

                scalar pdfValue = pdf(alpha, beta, zi);

                scalar dZ = pdfValue * volPar[RIFcelli];;

                pdfIntegral += dZ;

                estZ += zi *  dZ;

                sootRRCFD[CFDcelli] += sootRRPar[RIFcelli] * dZ;
                rhosFvRRCFD[CFDcelli] += rhosFvRRPar[RIFcelli] * dZ;
                cNpRRCFD[CFDcelli] += cNpRRPar[RIFcelli] * dZ;


            }

            bool success = true;

            scalar invPdfIntegral = 1.0/(pdfIntegral+VSMALL);

            estZ = estZ * invPdfIntegral;

            if
            (
                mag(estZ - Zi)/Zi > .1
                ||
                pdfIntegral < VSMALL
            )
            {

                nWithPdfProblems++;

                label curLabel = getClosestIndex(Zi, Zsort);

                Switch useClosest = false;

                if(!useClosest)
                {

                    scalar f1 = 0;
                    scalar f2 = 0;
                    label ZcloseLabel = -1;
                    label ZneighbourLabel = -1;
                    weigthingFactorsForInterpolation(f1, f2, ZcloseLabel, ZneighbourLabel, curLabel, Zi, Zsort, Zpar);

                    sootRRCFD[CFDcelli] = f2*sootRRPar[ZcloseLabel]+f1*sootRRPar[ZneighbourLabel];
                    rhosFvRRCFD[CFDcelli] = f2*rhosFvRRPar[ZcloseLabel]+f1*rhosFvRRPar[ZneighbourLabel];
                    cNpRRCFD[CFDcelli] = f2*cNpRRPar[ZcloseLabel]+f1*cNpRRPar[ZneighbourLabel];


                }
                else
                {
                    sootRRCFD[CFDcelli] = sootRRPar[Zsort.indices()[curLabel]];
                    rhosFvRRCFD[CFDcelli] = rhosFvRRPar[Zsort.indices()[curLabel]];
                    cNpRRCFD[CFDcelli] = cNpRRPar[Zsort.indices()[curLabel]];
                }

            }
            else
            {
                nPdf++;

                sootRRCFD[CFDcelli] *= invPdfIntegral;
                rhosFvRRCFD[CFDcelli] *= invPdfIntegral;
                cNpRRCFD[CFDcelli] *= invPdfIntegral;

            }

            if(!success)
            {


                label curLabel = getClosestIndex(Zi, Zsort);

                Switch useClosest = false;

                if(!useClosest)
                {

                    scalar f1 = 0;
                    scalar f2 = 0;
                    label ZcloseLabel = -1;
                    label ZneighbourLabel = -1;
                    weigthingFactorsForInterpolation(f1, f2, ZcloseLabel, ZneighbourLabel, curLabel, Zi, Zsort, Zpar);

                    sootRRCFD[CFDcelli] = f2*sootRRPar[ZcloseLabel]+f1*sootRRPar[ZneighbourLabel];
                    rhosFvRRCFD[CFDcelli] = f2*rhosFvRRPar[ZcloseLabel]+f1*rhosFvRRPar[ZneighbourLabel];
                    cNpRRCFD[CFDcelli] = f2*cNpRRPar[ZcloseLabel]+f1*cNpRRPar[ZneighbourLabel];

                }
                else
                {
                    sootRRCFD[CFDcelli] = sootRRPar[Zsort.indices()[curLabel]];
                    rhosFvRRCFD[CFDcelli] = rhosFvRRPar[Zsort.indices()[curLabel]];
                    cNpRRCFD[CFDcelli] = cNpRRPar[Zsort.indices()[curLabel]];
                }
            }
        }
        else
        {

            // just for now. Use volPointInterpolation in the very near future... for a
            // correct evaluation of the species mass fraction also when combustion is
            // terminated.

            {

                label curLabel = getClosestIndex(Zi, Zsort);

                Switch useClosest = false;

                if(!useClosest)
                {

                    scalar f1 = 0;
                    scalar f2 = 0;
                    label ZcloseLabel = -1;
                    label ZneighbourLabel = -1;
                    weigthingFactorsForInterpolation(f1, f2, ZcloseLabel, ZneighbourLabel, curLabel, Zi, Zsort, Zpar);

                    sootRRCFD[CFDcelli] = f2*sootRRPar[ZcloseLabel]+f1*sootRRPar[ZneighbourLabel];
                    rhosFvRRCFD[CFDcelli] = f2*rhosFvRRPar[ZcloseLabel]+f1*rhosFvRRPar[ZneighbourLabel];
                    cNpRRCFD[CFDcelli] = f2*cNpRRPar[ZcloseLabel]+f1*cNpRRPar[ZneighbourLabel];
                }
                else
                {
                    sootRRCFD[CFDcelli] = sootRRPar[Zsort.indices()[curLabel]];
                    rhosFvRRCFD[CFDcelli] = rhosFvRRPar[Zsort.indices()[curLabel]];
                    cNpRRCFD[CFDcelli] = cNpRRPar[Zsort.indices()[curLabel]];
                }

            }

        }

    }


}

void TRIF::getAverageMassFraction
(
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& alphaField,
    const volScalarField& betaField,
    volScalarField& YoutputCFD,
    const word name
) const
{

    const volScalarField& YoutputRIF(regionMesh().lookupObject<volScalarField>(name));

    label nProc = Pstream::nProcs();
    labelList curSize(nProc, 0);

    label globalZMeshSize = T_.size();

    label localZMeshSize = T_.size();
    curSize[Pstream::myProcNo()] = localZMeshSize;

    forAll(curSize, kk)
    {
        reduce(curSize[kk], sumOp<label>());
    }

    reduce(globalZMeshSize, sumOp<scalar>());

    scalarField YOutputPar(globalZMeshSize, 0.0);

    scalarField Zpar(globalZMeshSize, 0.0);
    scalarField volPar(globalZMeshSize, 0.0);
    scalarField rhoPar(globalZMeshSize, 0.0);

    label curProc = Pstream::myProcNo();

    label startLabel = 0;


    for(label j = 1; j <= curProc; j++)
    {
        startLabel += curSize[j-1];
    }


    label endLabel = startLabel + curSize[curProc];

    label curCellZ = 0;

    for(label j = startLabel; j < endLabel; j++)
    {
        Zpar[j] = regionMesh().C()[curCellZ].x();
        volPar[j] = regionMesh().V()[curCellZ];

        rhoPar[j] = rho_[curCellZ];

        YOutputPar[j] = YoutputRIF[curCellZ];

        curCellZ++;
    }

    reduce(Zpar, sumOp<scalarField>());
    reduce(rhoPar, sumOp<scalarField>());
    reduce(volPar, sumOp<scalarField>());
    reduce(YOutputPar, sumOp<scalarField>());

    SortableList<scalar> Zsort(Zpar);

    if(verbose_)
    {
        Info << "Computing average " << name << endl;
    }

    label nPdf = 0;
    label nInside = 0;
    label nNotMass = 0;
    label nWithPdfProblems = 0;
    label nAlphaOrBeta = 0;
    scalar maxPDFremoved = -GREAT;
    scalar maxZremoved = -GREAT;
    scalar maxZinPDF = -GREAT;


    forAll(Z, CFDcelli)
    {
        // Calculate reaction rate for each cell in the CFD domain

        const scalar& Zi = Z[CFDcelli];

        const scalar Z2i = Z2[CFDcelli];

        scalar alpha = alphaField[CFDcelli];

        scalar beta = betaField[CFDcelli];

        if
        (
            (alpha > SMALL)
            &&
            (beta > SMALL)
            &&
            (alpha < maxAlpha_)
            &&
            (beta < maxBeta_)
            &&
            Zi > minZ_
            &&
            !deltaPDF_
        )
        {

            scalar estZ = 0.0;

            nInside++;

            scalar pdfIntegral = 0.0;

            label inertIndex = 0;

            scalar inertPrePDF = 0.0;

            scalar Yt = 0;

            YoutputCFD[CFDcelli] = 0.0;

            forAll(rhoPar, RIFcelli)
            {

                scalar zi = Zpar[RIFcelli];

                scalar pdfValue = pdf(alpha, beta, zi);

                scalar dZ = pdfValue * volPar[RIFcelli];;

                pdfIntegral += dZ;

                estZ += zi *  dZ;

                YoutputCFD[CFDcelli] += YOutputPar[RIFcelli] * dZ;

            }

            bool success = true;

            scalar invPdfIntegral = 1.0/(pdfIntegral+VSMALL);

            estZ = estZ * invPdfIntegral;

            if
            (
                mag(estZ - Zi)/Zi > .1
                ||
                pdfIntegral < VSMALL
            )
            {

                nWithPdfProblems++;

                label curLabel = getClosestIndex(Zi, Zsort);

                Switch useClosest = false;

                if(!useClosest)
                {

                    scalar f1 = 0;
                    scalar f2 = 0;
                    label ZcloseLabel = -1;
                    label ZneighbourLabel = -1;
                    weigthingFactorsForInterpolation(f1, f2, ZcloseLabel, ZneighbourLabel, curLabel, Zi, Zsort, Zpar);

                    YoutputCFD[CFDcelli] = f2*YOutputPar[ZcloseLabel]+f1*YOutputPar[ZneighbourLabel];

                }
                else
                {
                    YoutputCFD[CFDcelli] = YOutputPar[Zsort.indices()[curLabel]];
                }

            }
            else
            {
                nPdf++;
                YoutputCFD[CFDcelli] *= invPdfIntegral;
            }

            if(!success)
            {

                label curLabel = getClosestIndex(Zi, Zsort);

                Switch useClosest = false;

                if(!useClosest)
                {

                    scalar f1 = 0;
                    scalar f2 = 0;
                    label ZcloseLabel = -1;
                    label ZneighbourLabel = -1;
                    weigthingFactorsForInterpolation(f1, f2, ZcloseLabel, ZneighbourLabel, curLabel, Zi, Zsort, Zpar);

                    YoutputCFD[CFDcelli] = f2*YOutputPar[ZcloseLabel]+f1*YOutputPar[ZneighbourLabel];

                }
                else
                {
                    YoutputCFD[CFDcelli] = YOutputPar[Zsort.indices()[curLabel]];
                }


            }


        }
        else
        {

            // just for now. Use volPointInterpolation in the very near future... for a
            // correct evaluation of the species mass fraction also when combustion is
            // terminated.

            for(label ns = 0; ns < YoutputCFD.size(); ns++)
            {
                label curLabel = getClosestIndex(Zi, Zsort);

                Switch useClosest = false;

                if(!useClosest)
                {

                    scalar f1 = 0;
                    scalar f2 = 0;
                    label ZcloseLabel = -1;
                    label ZneighbourLabel = -1;
                    weigthingFactorsForInterpolation(f1, f2, ZcloseLabel, ZneighbourLabel, curLabel, Zi, Zsort, Zpar);

                    YoutputCFD[CFDcelli] = f2*YOutputPar[ZcloseLabel]+f1*YOutputPar[ZneighbourLabel];

                }
                else
                {
                    YoutputCFD[CFDcelli] = YOutputPar[Zsort.indices()[curLabel]];
                }


            }

        }

    }

}

void TRIF::updateRRSpecies
(
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& alphaField,
    const volScalarField& betaField,
    PtrList<volScalarField>& RRiCFD
) const
{}

void TRIF::updateRRSpeciesParallel
(
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& alphaField,
    const volScalarField& betaField,
    PtrList<volScalarField>& RRiCFD
) const
{}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace surfaceFilmModels
} // End namespace regionModels
} // End namespace Foam

// ************************************************************************* //

