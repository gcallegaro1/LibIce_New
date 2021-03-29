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

#include "flameletList.H"
#include "flameletCombustionModel.H"
#include "fvMesh.H"
#include "volFields.H"
#include "zeroGradientFvPatchFields.H"
#include "interpolateXY.H"
#include "pdfFunctions.H"
//#include "AdaptiveIntegrator.hpp"
//#include "Integrator.hpp"

namespace Foam
{

void flameletList::updateChemicalCompositionVirtualFuel
(
    const PtrList<volScalarField>& If,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& alphaField,
    const volScalarField& betaField,
    PtrList<volScalarField>& YCFD,
    PtrList<volScalarField>& Youtput,
    volScalarField& sootCFD,
    volScalarField& nsootCFD,
    volScalarField& fvCFD,
    const wordList& speciesToIntegrate,
    const word& fuelName,
    const scalar& cFuel,
    const scalar& hFuel,
    const scalar& oFuel,
    const scalar& nFuel,
    const scalar& stoichiometricMixtureFraction,
    volScalarField& RRNOCFD,
    volScalarField& RRNO2CFD,
    volScalarField& RRN2OCFD,
    const boolList& activeFlamelets
)
{
    PtrList<autoPtr<flameletCombustionModelType> >& flamelets = *this;

    const volScalarField& rhoCFD = Z.mesh().lookupObject<volScalarField>("rho");

    volScalarField zErr
    (
        IOobject
        (
            "zErr",
            Z.time().timeName(),
            Z.mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    volScalarField zFromBetaPDF
    (
        IOobject
        (
            "zFromBetaPDF",
            Z.time().timeName(),
            Z.mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    forAll(flamelets, nf)
    {
        if
        (
            nf == 0
            ||
            (nf > 0 && activeFlamelets[nf])
        )
        {
            if(!flamelets[nf]->computedVirtualSpeciesDistribution())
            {
                Info << "Updating virtual species composition and output vectors for flamelet " << nf << endl;
                flamelets[nf]->getVirtualSpeciesComposition(cFuel, hFuel, oFuel, nFuel, stoichiometricMixtureFraction);
                Info << "Updaring parallel vectors for flamelet " << nf << endl;
                flamelets[nf]->updateParallelVectors();
                Info << "Updaring interpolation vectors for flamelet " << nf << endl;
                flamelets[nf]->updateInterpolationVectors();
                flamelets[nf]->computedVirtualSpeciesDistribution() = true;
            }
        }
    }

    labelList activeFlameletsId(0);

    for(label nf = 0; nf < nFlamelets_; nf++)
    {
        if(nf == 0)
        {
            activeFlameletsId.append(nf);
        }
        if(nf != 0)
        {
            if(activeFlamelets[nf])
            {
                activeFlameletsId.append(nf);
            }
        }
    }

    Info << "activeFlameletsId = " << activeFlameletsId << endl;

    Info << "Updating chemical composition for all flamelets" << endl;

    label nPdf = 0;
    label nInside = 0;
    label nNotMass = 0;
    label nWithPdfProblems = 0;
    label nWithPdfProblemsInZRange = 0;
    label nAlphaOrBeta = 0;
    scalar maxPDFremoved = -GREAT;
    scalar maxZremoved = -GREAT;
    scalar maxZinPDF = -GREAT;

    scalar mInside = 0.0;
    scalar mPDF = 0.0;

    label nLimitedSeg = 0;
    label nLimitedSegSup = 0;
    label nLimitedSegInf = 0;
    label nCorrected = 0;
    label nRestored = 0;

    label nSimpsonPoints = 21;
//    label nSimpsonPoints = 10001;

    Info << "Simpson vectors" << endl;

    PtrList<scalarField> virtualFuelZForSimpson(nFlamelets_);
    PtrList<scalarField> virtualCO2ZForSimpson(nFlamelets_);
    PtrList<scalarField> virtualCOZForSimpson(nFlamelets_);
    PtrList<scalarField> virtualH2OZForSimpson(nFlamelets_);
    PtrList<scalarField> virtualO2ZForSimpson(nFlamelets_);
    PtrList<scalarField> virtualN2ZForSimpson(nFlamelets_);
    PtrList<scalarField> virtualH2ZForSimpson(nFlamelets_);

    PtrList<PtrList<scalarField> > YOutputForSimpson(nFlamelets_);

    PtrList<scalarField> RRNOForSimpson(nFlamelets_);
    PtrList<scalarField> RRNO2ForSimpson(nFlamelets_);
    PtrList<scalarField> RRN2OForSimpson(nFlamelets_);

    scalarField zForSimpson(2*(nSimpsonPoints+1));
    scalarField simpsonWeights(2*(nSimpsonPoints+1));
    scalarField simpsonDelta(2*(nSimpsonPoints+1));

    Info << "Simpson vectors 2" << endl;

    for(label nf = 0; nf < nFlamelets_; nf++)
    {
        if(activeFlamelets[nf])
        {

//            Info << "Simpson vectors 3" << endl;

            virtualFuelZForSimpson.set
            (
                nf,
                new scalarField(2*(nSimpsonPoints+1), 0)
            );

//            Info << "Simpson vectors 4" << endl;
            virtualCO2ZForSimpson.set
            (
                nf,
                new scalarField(2*(nSimpsonPoints+1), 0)
            );

//            Info << "Simpson vectors 5" << endl;
            virtualCOZForSimpson.set
            (
                nf,
                new scalarField(2*(nSimpsonPoints+1), 0)
            );

//            Info << "Simpson vectors 6" << endl;
            virtualH2OZForSimpson.set
            (
                nf,
                new scalarField(2*(nSimpsonPoints+1), 0)
            );

//            Info << "Simpson vectors 7" << endl;
            virtualO2ZForSimpson.set
            (
                nf,
                new scalarField(2*(nSimpsonPoints+1), 0)
            );

//            Info << "Simpson vectors 8" << endl;
            virtualN2ZForSimpson.set
            (
                nf,
                new scalarField(2*(nSimpsonPoints+1), 0)
            );

//            Info << "Simpson vectors 9" << endl;
            virtualH2ZForSimpson.set
            (
                nf,
                new scalarField(2*(nSimpsonPoints+1), 0)
            );

//            Info << "Simpson vectors 10" << endl;

            YOutputForSimpson.set(nf, new PtrList<scalarField>(flamelets[nf]->outputSpeciesIndexes().size()));

            for(label oi = 0; oi < flamelets[nf]->outputSpeciesIndexes().size(); oi++)
            {
                YOutputForSimpson[nf].set
                (
                    oi,
                    new scalarField(2*(nSimpsonPoints+1), 0)
                );
            }

//            Info << "Simpson vectors 11" << endl;
            RRNOForSimpson.set
            (
                nf,
                new scalarField(2*(nSimpsonPoints+1), 0)
            );

//            Info << "Simpson vectors 12" << endl;
            RRNO2ForSimpson.set
            (
                nf,
                new scalarField(2*(nSimpsonPoints+1), 0)
            );

            Info << "Simpson vectors 13" << endl;
            RRN2OForSimpson.set
            (
                nf,
                new scalarField(2*(nSimpsonPoints+1), 0)
            );
        }
    }

    scalar dz1Simpson = 2.0 * stoichiometricMixtureFraction / scalar(nSimpsonPoints);
    scalar dz2Simpson = (1.0 -  2.0 * stoichiometricMixtureFraction) / scalar(nSimpsonPoints);

    label curZIndex = 0;
    for(label is = 0; is < nSimpsonPoints+1; is++)
    {

        zForSimpson[curZIndex] = scalar(is)*dz1Simpson;
        simpsonDelta[curZIndex] = dz1Simpson/3.0;

        if ( is % 2 == 0)
        {
            simpsonWeights[curZIndex] = 2.0;
        }
        else
        {
            simpsonWeights[curZIndex] = 4.0;
        }
        curZIndex++;
    }
    
    simpsonWeights[0] = 1.0;
    simpsonWeights[curZIndex-1] = 1.0;

    label curIndexAtSplit = curZIndex-1;

    for(label is = 0; is < nSimpsonPoints+1; is++)
    {

        zForSimpson[curZIndex] = zForSimpson[curIndexAtSplit]+scalar(is)*dz2Simpson;
        simpsonDelta[curZIndex] = dz2Simpson/3.0;

        if ( is % 2 == 0)
        {
            simpsonWeights[curZIndex] = 2.0;
        }
        else
        {
            simpsonWeights[curZIndex] = 4.0;
        }

        curZIndex++;
    }
    simpsonWeights[curIndexAtSplit] = 1.0;
    simpsonWeights[curIndexAtSplit+1] = 1.0;
    simpsonWeights[curZIndex-1] = 1.0;

    zForSimpson[0] = zForSimpson[1]/10.0;

    forAll(zForSimpson, zi)
    {
        Info << "zForSimpson = " << zForSimpson[zi] << ", simpsonWeights = " << simpsonWeights[zi] << ", delta = " << simpsonDelta[zi] << endl;
    }

//    Info << "zForSimpson = " << zForSimpson << endl;

    for(label nf = 0; nf < nFlamelets_; nf++)
    {
        if(activeFlamelets[nf])
        {

            forAll(zForSimpson, izi)
            {
//                Info << "set Simpson 1" << endl;
                virtualFuelZForSimpson[nf] = interpolateXY(zForSimpson[izi], flamelets[nf]->zInterp(), flamelets[nf]->virtualFuelZInterp());

//                Info << "set Simpson 2" << endl;
                virtualCO2ZForSimpson[nf] = interpolateXY(zForSimpson[izi], flamelets[nf]->zInterp(), flamelets[nf]->virtualCO2ZInterp());

//                Info << "set Simpson 3" << endl;
                virtualCOZForSimpson[nf] = interpolateXY(zForSimpson[izi], flamelets[nf]->zInterp(), flamelets[nf]->virtualCOZInterp());

//                Info << "set Simpson 4" << endl;
                virtualH2OZForSimpson[nf] = interpolateXY(zForSimpson[izi], flamelets[nf]->zInterp(), flamelets[nf]->virtualH2OZInterp());

//                Info << "set Simpson 5" << endl;
                virtualO2ZForSimpson[nf] = interpolateXY(zForSimpson[izi], flamelets[nf]->zInterp(), flamelets[nf]->virtualO2ZInterp());

//                Info << "set Simpson 6" << endl;
                virtualN2ZForSimpson[nf] = interpolateXY(zForSimpson[izi], flamelets[nf]->zInterp(), flamelets[nf]->virtualN2ZInterp());

//                Info << "set Simpson 7" << endl;
                virtualH2ZForSimpson[nf] = interpolateXY(zForSimpson[izi], flamelets[nf]->zInterp(), flamelets[nf]->virtualH2ZInterp());

//                Info << "set Simpson 8" << endl;
                for(label oi = 0; oi < flamelets[nf]->outputSpeciesIndexes().size(); oi++)
                {
                    YOutputForSimpson[nf][oi] = interpolateXY(zForSimpson[izi], flamelets[nf]->zInterp(), flamelets[nf]->YOutputInterp()[oi]);
                }

//                Info << "set Simpson 9" << endl;
                RRNOForSimpson[nf] = interpolateXY(zForSimpson[izi], flamelets[nf]->zInterp(), flamelets[nf]->RRNOInterp());

//                Info << "set Simpson 10" << endl;
                RRNO2ForSimpson[nf] = interpolateXY(zForSimpson[izi], flamelets[nf]->zInterp(), flamelets[nf]->RRNO2Interp());

//                Info << "set Simpson 11" << endl;
                RRN2OForSimpson[nf] = interpolateXY(zForSimpson[izi], flamelets[nf]->zInterp(), flamelets[nf]->RRN2OInterp());

            }
        }
    }

    forAll(Z, CFDcelli)
    {

        const scalar& Zi = Z[CFDcelli];

        scalar Z2i = Z2[CFDcelli];

        scalar segZ2i = Z2i / (Zi * (1.0 - Zi) + SMALL);
        scalar alpha = alphaField[CFDcelli];
        scalar beta = betaField[CFDcelli];

        bool segLimitedSup = false;
        bool segLimitedInf = false;

        Switch useClosest = false;
        label calcMethod = -1;
        scalar estZ = 0.0;

        if
        (
            (alpha > SMALL)
            &&
            (beta > SMALL)
            &&
            /*
            (alpha <  flamelets[0]->maxAlphaBetaValue())
            &&
            (beta < flamelets[0]->maxAlphaBetaValue())
            */
            (alpha <   flamelets[0]->maxAlphaBetaValue())
            &&
            (beta <  flamelets[0]->maxAlphaBetaValue())
            &&
            (alpha >  1)
            &&
            (beta > 1)
            &&
            Zi > minZ_
            &&
            !flamelets[0]->deltaPDF()
        )
        {

            estZ = 0.0;

            nInside++;

            mInside += rhoCFD[CFDcelli]*Z[CFDcelli];

            scalar pdfIntegral = 0.0;

            label inertIndex = 0;

            scalar inertPrePDF = 0.0;

            scalar Yt = 0;

            forAll(YCFD, ns)
            {
                YCFD[ns][CFDcelli] = 0.0;
            }

            forAll(flamelets[0]->outputSpeciesIndexes(), ns)
            {
                Youtput[ns][CFDcelli] = 0;
            }

            sootCFD[CFDcelli] = 0.0;
            nsootCFD[CFDcelli] = 0.0;
            fvCFD[CFDcelli] = 0.0;

            RRNOCFD[CFDcelli] = 0.0;
            RRNO2CFD[CFDcelli] = 0.0;
            RRN2OCFD[CFDcelli] = 0.0;


            scalar zAtPMax = (alpha - 1.0)/(alpha + beta - 2);
            scalar betaMax = GREAT;

            if(zAtPMax > SMALL)
            {
                betaMax =
                            flamelets[0]->useApproximatedPow()?
                            fastPdf(alpha, beta, zAtPMax)
                            :
                            pdf(alpha, beta, zAtPMax);
            }

            scalar zMinForIntegral = 0;
            scalar zMaxForIntegral = 1.0;

            if(zAtPMax > SMALL)
            {
                zMinForIntegral = pow(1e-5*betaMax, 1.0 / (alpha -1));
            }
            if(zAtPMax > SMALL)
            {
                zMaxForIntegral = 1.0 - pow(1e-5*betaMax, 1.0 / (beta -1));
            }

            #include "SimpsonIntegrationFlameletList.H"



            bool success = true;

            scalar invPdfIntegral = 1.0/(pdfIntegral+VSMALL);

            estZ = estZ * invPdfIntegral;


            zErr[CFDcelli] = mag(estZ - Zi)/(Zi+VSMALL);
            zFromBetaPDF[CFDcelli] = (estZ);

            Pout<< "integrated, pdfIntegral = " << pdfIntegral 
                << ", estZ = " << estZ << ", Zi = " << Zi 
                << ", alpha = " << alpha << ", beta = " << beta << ", er = " << mag(estZ-Zi)/(Zi)*100 << endl;

            if
            (
                mag(estZ - Zi)/(Zi+1e-6) > flamelets[0]->errMaxBetaPDF()
                ||
                pdfIntegral < VSMALL
            )
            {

                nWithPdfProblems++;

                calcMethod = 2;

                const scalarField& zInterp = flamelets[0]->zInterp();

                estZ = interpolateXY(Zi, zInterp, zInterp);
                zErr[CFDcelli] = mag(estZ - Zi)/(Zi+VSMALL);
                zFromBetaPDF[CFDcelli] = (estZ);

                forAll(activeFlameletsId, ai)
                {

                    label nf = activeFlameletsId[ai];

                    {
                        YCFD[flamelets[0]->fuelIndexCFD()][CFDcelli] += If[nf][CFDcelli] * interpolateXY(Zi, zInterp, flamelets[nf]->virtualFuelZInterp());
                        YCFD[flamelets[0]->co2IndexCFD()][CFDcelli] += If[nf][CFDcelli] * interpolateXY(Zi, zInterp, flamelets[nf]->virtualCO2ZInterp());
                        YCFD[flamelets[0]->coIndexCFD()][CFDcelli] += If[nf][CFDcelli] * interpolateXY(Zi, zInterp, flamelets[nf]->virtualCOZInterp());
                        YCFD[flamelets[0]->h2oIndexCFD()][CFDcelli] += If[nf][CFDcelli] * interpolateXY(Zi, zInterp, flamelets[nf]->virtualH2OZInterp());
                        YCFD[flamelets[0]->o2IndexCFD()][CFDcelli] += If[nf][CFDcelli] * interpolateXY(Zi, zInterp, flamelets[nf]->virtualO2ZInterp());
                        YCFD[flamelets[0]->n2IndexCFD()][CFDcelli] += If[nf][CFDcelli] * interpolateXY(Zi, zInterp, flamelets[nf]->virtualN2ZInterp());
                        YCFD[flamelets[0]->h2IndexCFD()][CFDcelli] += If[nf][CFDcelli] * interpolateXY(Zi, zInterp, flamelets[nf]->virtualH2ZInterp());
                    }
                }

                YCFD[flamelets[0]->n2IndexCFD()][CFDcelli]
                                            =   1.0 -
                                                        (
                                                            YCFD[flamelets[0]->fuelIndexCFD()][CFDcelli] +
                                                            YCFD[flamelets[0]->co2IndexCFD()][CFDcelli] +
                                                            YCFD[flamelets[0]->h2oIndexCFD()][CFDcelli] +
                                                            YCFD[flamelets[0]->o2IndexCFD()][CFDcelli] +
                                                            YCFD[flamelets[0]->h2IndexCFD()][CFDcelli] +
                                                            YCFD[flamelets[0]->coIndexCFD()][CFDcelli]
                                                        );
                forAll(activeFlameletsId, ai)
                {

                    label nf = activeFlameletsId[ai];

                    {

                        forAll(flamelets[nf]->outputSpeciesIndexes(), ns)
                        {
                            label curSpeciesIndex = flamelets[nf]->outputSpeciesIndexes()[ns];
                            Youtput[ns][CFDcelli] += If[nf][CFDcelli] * interpolateXY(Zi, zInterp, flamelets[nf]->YOutputInterp()[ns]);
                        }

                        if(flamelets[nf]->integrateSootInBetaPDF())
                        {
                            sootCFD[CFDcelli] += If[nf][CFDcelli] * interpolateXY(Zi, zInterp, flamelets[nf]->sootInterp());
                            nsootCFD[CFDcelli] += If[nf][CFDcelli] * interpolateXY(Zi, zInterp, flamelets[nf]->nsootInterp());
                            fvCFD[CFDcelli] += If[nf][CFDcelli] * interpolateXY(Zi, zInterp, flamelets[nf]->fvInterp());
                        }

                        RRNOCFD[CFDcelli] += If[nf][CFDcelli] * interpolateXY(Zi, zInterp, flamelets[nf]->RRNOInterp());
                        RRNO2CFD[CFDcelli] += If[nf][CFDcelli] * interpolateXY(Zi, zInterp, flamelets[nf]->RRNO2Interp());
                        RRN2OCFD[CFDcelli] += If[nf][CFDcelli] * interpolateXY(Zi, zInterp, flamelets[nf]->RRN2OInterp());
                    }
                }

            }
            else
            {
                nPdf++;

                mPDF += rhoCFD[CFDcelli]*Z[CFDcelli];

                {

                    calcMethod = 3;
                    YCFD[flamelets[0]->fuelIndexCFD()][CFDcelli] *= invPdfIntegral;
                    YCFD[flamelets[0]->co2IndexCFD()][CFDcelli] *= invPdfIntegral;
                    YCFD[flamelets[0]->h2oIndexCFD()][CFDcelli] *= invPdfIntegral;
                    YCFD[flamelets[0]->o2IndexCFD()][CFDcelli]  *= invPdfIntegral;
                    YCFD[flamelets[0]->n2IndexCFD()][CFDcelli]  *= invPdfIntegral;
                    YCFD[flamelets[0]->coIndexCFD()][CFDcelli]  *= invPdfIntegral;
                    YCFD[flamelets[0]->h2IndexCFD()][CFDcelli]  *= invPdfIntegral;

                    if(flamelets[0]->integrateSootInBetaPDF())
                    {
                        sootCFD[CFDcelli] *= invPdfIntegral;
                        nsootCFD[CFDcelli] *= invPdfIntegral;
                        fvCFD[CFDcelli] *= invPdfIntegral;
                    }

                    YCFD[flamelets[0]->n2IndexCFD()][CFDcelli]
                                                =   1.0 -
                                                    (
                                                        YCFD[flamelets[0]->fuelIndexCFD()][CFDcelli] +
                                                        YCFD[flamelets[0]->co2IndexCFD()][CFDcelli] +
                                                        YCFD[flamelets[0]->h2oIndexCFD()][CFDcelli] +
                                                        YCFD[flamelets[0]->o2IndexCFD()][CFDcelli] +
                                                        YCFD[flamelets[0]->h2IndexCFD()][CFDcelli] +
                                                        YCFD[flamelets[0]->coIndexCFD()][CFDcelli]
                                                    );

                    forAll(flamelets[0]->outputSpeciesIndexes(), ns)
                    {
                        Youtput[ns][CFDcelli] *= invPdfIntegral;
                    }

                    RRNOCFD[CFDcelli] *= invPdfIntegral;
                    RRNO2CFD[CFDcelli] *= invPdfIntegral;
                    RRN2OCFD[CFDcelli] *= invPdfIntegral;
                }
            }

        }
        else
        {

            calcMethod = 6;

            forAll(YCFD, ns)
            {
                YCFD[ns][CFDcelli] = 0.0;
            }

            forAll(flamelets[0]->outputSpeciesIndexes(), ns)
            {
                Youtput[ns][CFDcelli] = 0;
            }

            sootCFD[CFDcelli] = 0.0;
            nsootCFD[CFDcelli] = 0.0;
            fvCFD[CFDcelli] = 0.0;

            RRNOCFD[CFDcelli] = 0.0;
            RRNO2CFD[CFDcelli] = 0.0;
            RRN2OCFD[CFDcelli] = 0.0;

            const scalarField& zInterp = flamelets[0]->zInterp();

            scalar estZ = interpolateXY(Zi, zInterp, zInterp);

            zErr[CFDcelli] = mag(estZ - Zi)/(Zi+VSMALL);

            zFromBetaPDF[CFDcelli] = (estZ);

            //Pout << "here, activeFlameletsId = " << activeFlameletsId << endl;

            forAll(activeFlameletsId, ai)
            {

                label nf = activeFlameletsId[ai];

                {

                    YCFD[flamelets[0]->fuelIndexCFD()][CFDcelli] += If[nf][CFDcelli]*interpolateXY(Zi, zInterp, flamelets[nf]->virtualFuelZInterp());
                    YCFD[flamelets[0]->co2IndexCFD()][CFDcelli] += If[nf][CFDcelli]*interpolateXY(Zi, zInterp, flamelets[nf]->virtualCO2ZInterp());
                    YCFD[flamelets[0]->coIndexCFD()][CFDcelli] += If[nf][CFDcelli]*interpolateXY(Zi, zInterp, flamelets[nf]->virtualCOZInterp());
                    YCFD[flamelets[0]->h2oIndexCFD()][CFDcelli] += If[nf][CFDcelli]*interpolateXY(Zi, zInterp, flamelets[nf]->virtualH2OZInterp());
                    YCFD[flamelets[0]->o2IndexCFD()][CFDcelli] += If[nf][CFDcelli]*interpolateXY(Zi, zInterp, flamelets[nf]->virtualO2ZInterp());
                    YCFD[flamelets[0]->n2IndexCFD()][CFDcelli] += If[nf][CFDcelli]*interpolateXY(Zi, zInterp, flamelets[nf]->virtualN2ZInterp());
                    YCFD[flamelets[0]->h2IndexCFD()][CFDcelli] += If[nf][CFDcelli]*interpolateXY(Zi, zInterp, flamelets[nf]->virtualH2ZInterp());

                }
            }

            YCFD[flamelets[0]->n2IndexCFD()][CFDcelli]
                                                =   1.0 -
                                                    (
                                                        YCFD[flamelets[0]->fuelIndexCFD()][CFDcelli] +
                                                        YCFD[flamelets[0]->co2IndexCFD()][CFDcelli] +
                                                        YCFD[flamelets[0]->h2oIndexCFD()][CFDcelli] +
                                                        YCFD[flamelets[0]->o2IndexCFD()][CFDcelli] +
                                                        YCFD[flamelets[0]->h2IndexCFD()][CFDcelli] +
                                                        YCFD[flamelets[0]->coIndexCFD()][CFDcelli]
                                                    );

            forAll(activeFlameletsId, ai)
            {

                label nf = activeFlameletsId[ai];

                {
                    forAll(flamelets[nf]->outputSpeciesIndexes(), ns)
                    {
                        Youtput[ns][CFDcelli] += If[nf][CFDcelli]*interpolateXY(Zi, zInterp, flamelets[nf]->YOutputInterp()[ns]);
                    }

                    if(flamelets[nf]->integrateSootInBetaPDF())
                    {
                        sootCFD[CFDcelli] += If[nf][CFDcelli]*interpolateXY(Zi, zInterp, flamelets[nf]->sootInterp());
                        nsootCFD[CFDcelli] += If[nf][CFDcelli]*interpolateXY(Zi, zInterp, flamelets[nf]->nsootInterp());
                        fvCFD[CFDcelli] += If[nf][CFDcelli]*interpolateXY(Zi, zInterp, flamelets[nf]->fvInterp());
                    }

                    RRNOCFD[CFDcelli] += If[nf][CFDcelli] * interpolateXY(Zi, zInterp, flamelets[nf]->RRNOInterp());
                    RRNO2CFD[CFDcelli] += If[nf][CFDcelli] * interpolateXY(Zi, zInterp, flamelets[nf]->RRNO2Interp());
                    RRN2OCFD[CFDcelli] += If[nf][CFDcelli] * interpolateXY(Zi, zInterp, flamelets[nf]->RRN2OInterp());
                }
            }

        }

    }

    if(flamelets[0]->writeBetaPDFStats())
    {
        scalar zSize = Z.size();
        reduce(nPdf, sumOp<label>());
        reduce(zSize, sumOp<label>());
        reduce(nInside, sumOp<label>());
        reduce(nNotMass, sumOp<label>());

        reduce(nCorrected, sumOp<label>());
        reduce(nRestored, sumOp<label>());
        reduce(nWithPdfProblems, sumOp<label>());
        reduce(nWithPdfProblemsInZRange, sumOp<label>());
        reduce(nAlphaOrBeta, sumOp<label>());
        reduce(maxPDFremoved, maxOp<scalar>());
        reduce(maxZinPDF, maxOp<scalar>());
        reduce(maxZremoved, minOp<scalar>());
        reduce(mInside, sumOp<scalar>());
        reduce(mPDF, sumOp<scalar>());


        Info    << "nCells computed by pdf = " << nPdf << "\n"
                << "cells inside = " << nInside << "\n"
                << "cells w/o mass conservation = " << nNotMass << "\n"
                << "pct = " << scalar(nNotMass)/(scalar(nPdf)+SMALL)*100. << "%" << "\n"
                << "total cell size = " << zSize << endl;

        Info    << "nCells computed by pdf = " << nPdf << "\n"
                << "cells with PDF problems = " << nWithPdfProblems << "\n"
                << "cells with PDF problems in 0.01 < Z < 0.5 = " << nWithPdfProblemsInZRange << "\n"
                << "nWithPdfProblemsInZRange/tot = " << scalar(nWithPdfProblemsInZRange)/scalar(nPdf+SMALL) << "\n"
                << "cells where alpha or beta were reset = " << nAlphaOrBeta << "\n"
                << "maxPDFRemoved = " << maxPDFremoved << "\n"
                << "maxZinPDF = " << maxZinPDF << "\n"
                << "maxZRemoved = " << maxZremoved << endl;

        Info << "mass counted in beta-pdf = " << mInside << ", mass integrated by betaPDF = " << mPDF << ", ratio = " << mPDF/(mInside+SMALL) << endl;

    }

    if(Z.time().outputTime())
    {
        zErr.write();
        zFromBetaPDF.write();
    }

    volScalarField deltaZ = Z - zFromBetaPDF;


    scalar errFuelMass = (fvc::domainIntegrate(rhoCFD*deltaZ).value()) / (fvc::domainIntegrate(rhoCFD*Z).value() + SMALL);

    Info << "fuel mass from Z = " << fvc::domainIntegrate(rhoCFD*Z).value() * 1e6 << " mg " << endl;
    Info << "fuel mass from ZPDF = " << fvc::domainIntegrate(rhoCFD*zFromBetaPDF).value() * 1e6 << " mg " << endl;
    Info << "errFuelMass = " << errFuelMass*100. << "%" <<  "fuel mass from Z = " << fvc::domainIntegrate(rhoCFD*Z).value() * 1e6 << " mg " << endl;

    Info << "Updated chemical composition for all flamelets" << endl;

}

}
