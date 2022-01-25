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
#include "interpolateXY.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


namespace Foam
{
namespace regionModels
{
namespace flameletCombustionModels
{

void TRIF::updateChemicalCompositionParallelVirtualFuel
(
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& alphaField,
    const volScalarField& betaField,
    PtrList<volScalarField>& YCFD,
    PtrList<volScalarField>& Youtput,
    const volScalarField& XSt,
    volScalarField& sootCFD,
    volScalarField& nsootCFD,
    volScalarField& fvCFD,
    const wordList& speciesToIntegrate,
    const word& fuelName,
    const scalar& cFuel,
    const scalar& hFuel,
    const scalar& oFuel,
    const scalar& nFuel,
    const scalar& stoichiometricMixtureFraction
)
{

    if(verbose_)
    {
        Info << "TRIF::updateChemicalCompositionParallelVirtualFuel" << endl;
    }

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

    if(!computedVirtualSpeciesDistribution_)
    {
//        Info << "Updating virtual species composition and output vectors" << endl;
        getVirtualSpeciesComposition(cFuel, hFuel, oFuel, nFuel, stoichiometricMixtureFraction);

        updateParallelVectors();
        updateInterpolationVectors();

//        Info << "YOutputPar_ size = " << YOutputPar_.size() << endl;

/*
        forAll(YOutputPar_, i)
        {
            Info << "Name : " << fcl_->outputSpecies()[i] << ", max = " << max(YOutputPar_[i]) << ", min = " << min(YOutputPar_[i]) << endl;
        }
*/
        computedVirtualSpeciesDistribution_ = true;
    }

    if(verbose_)
    {
        Info << "Updating chemical composition" << endl;
    }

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

    forAll(Z, CFDcelli)
    {

        const scalar& Zi = Z[CFDcelli];

        scalar Z2i = Z2[CFDcelli];

        scalar segZ2i = Z2i / (Zi * (1.0 - Zi) + SMALL);
        scalar Chii = XSt[CFDcelli];
        scalar alpha = alphaField[CFDcelli];
        scalar beta = betaField[CFDcelli];

        bool segLimitedSup = false;
        bool segLimitedInf = false;

        //limitAlphaBeta(alpha, beta);

        Switch useClosest = false;
        scalar estZ = 0.0;
        if
        (
            (alpha > SMALL)
            &&
            (beta > SMALL)
            &&
            (alpha < maxAlphaBetaValue_)
            &&
            (beta < maxAlphaBetaValue_)
            &&
            Zi > minZ_
            &&
            !deltaPDF_
        )
        {

            if(segZ2i < segZ2Min_)
            {
                segLimitedInf = true;
                nLimitedSegInf++;
                nLimitedSeg++;
                Z2i = segZ2Min_ * Zi * (1-Zi);
                alpha = Beta1(Zi, Z2i);
                beta = Beta2(Zi, Z2i);
            }
            else if(segZ2i > segZ2Max_)
            {
                segLimitedSup = true;
                nLimitedSegSup++;
                nLimitedSeg++;
                Z2i = segZ2Max_ * Zi * (1-Zi);
                alpha = Beta1(Zi, Z2i);
                beta = Beta2(Zi, Z2i);
            }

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

            forAll(fcl_->outputSpecies(), ns)
            {
                Youtput[ns][CFDcelli] = 0;
            }

            sootCFD[CFDcelli] = 0.0;
            nsootCFD[CFDcelli] = 0.0;
            fvCFD[CFDcelli] = 0.0;

            if(!useInterpolationForBetaPDFIntegration_)
            {

                forAll(rhoPar_, RIFcelli)
                {

                    scalar pdfValue = pdf(alpha, beta, Zpar_[RIFcelli]);

                    if(pdfValue > VSMALL)
                    {
                        scalar dZ = pdfValue * volPar_[RIFcelli];

                        pdfIntegral += dZ;

                        estZ += Zpar_[RIFcelli] *  dZ;

                        //YfuelTest[CFDcelli] += Ypar[fuelIndex_][RIFcelli] * dZ;

                        YCFD[fuelIndexCFD_][CFDcelli] += virtualFuelZPar_[RIFcelli] * dZ;
                        YCFD[co2IndexCFD_][CFDcelli] += virtualCO2ZPar_[RIFcelli] * dZ;
                        YCFD[coIndexCFD_][CFDcelli] += virtualCOZPar_[RIFcelli] * dZ;
                        YCFD[h2oIndexCFD_][CFDcelli] += virtualH2OZPar_[RIFcelli] * dZ;
                        YCFD[o2IndexCFD_][CFDcelli] += virtualO2ZPar_[RIFcelli] * dZ;
                        YCFD[n2IndexCFD_][CFDcelli] += virtualN2ZPar_[RIFcelli] * dZ;
                        YCFD[h2IndexCFD_][CFDcelli] += virtualH2ZPar_[RIFcelli] * dZ;

                        forAll(fcl_->outputSpecies(), ns)
                        {
                            Youtput[ns][CFDcelli] += YOutputPar_[ns][RIFcelli] * dZ;
                        }

                        if(integrateSootInBetaPDF_)
                        {
                            sootCFD[CFDcelli] += sootPar_[RIFcelli] *  dZ;
                            nsootCFD[CFDcelli] += nsootPar_[RIFcelli] *  dZ;
                            fvCFD[CFDcelli] += fvPar_[RIFcelli] *  dZ;
                        }
                    }
                }

            }
            else
            {
                #include "correctCompositionWithInterpolationTRIF.H"
            }

            bool success = true;

            scalar invPdfIntegral = 1.0/(pdfIntegral+VSMALL);

            estZ = estZ * invPdfIntegral;

            zErr[CFDcelli] = mag(estZ - Zi)/(Zi+VSMALL);
            zFromBetaPDF[CFDcelli] = (estZ);


            if(!useInterpolationForBetaPDFIntegration_)
            {

                scalar meshError = mag(estZ - Zi)/(Zi+1e-3);

                if(meshError > maxMeshError_)
                {

                    scalar meshErrorOld = meshError;
                    scalar estZOld = estZ;
                    scalar pdfIntegralOld = pdfIntegral;
                    estZ = 0;
                    pdfIntegral = 0;

                    nCorrected++;

                    inertIndex = 0;

                    inertPrePDF = 0.0;

                    Yt = 0;

                    scalarField YCFDOld(YCFD.size(), 0);
                    forAll(YCFD, ns)
                    {
                        YCFDOld[ns] = YCFD[ns][CFDcelli];
                    }
                    scalarField YOutputOld(Youtput.size(), 0);
                    forAll(YOutputOld, ns)
                    {
                        YOutputOld[ns] = Youtput[ns][CFDcelli] ;
                    }
                    scalar sootOld = sootCFD[CFDcelli];
                    scalar nsootOld = nsootCFD[CFDcelli];
                    scalar fvCFDOld = fvCFD[CFDcelli];

                    forAll(YCFD, ns)
                    {
                        YCFD[ns][CFDcelli] = 0.0;
                    }

                    forAll(fcl_->outputSpecies(), ns)
                    {
                        Youtput[ns][CFDcelli] = 0;
                    }

                    sootCFD[CFDcelli] = 0.0;
                    nsootCFD[CFDcelli] = 0.0;
                    fvCFD[CFDcelli] = 0.0;

                    #include "correctCompositionWithInterpolationTRIF.H"

                    invPdfIntegral = 1.0/(pdfIntegral+VSMALL);

                    estZ = estZ * invPdfIntegral;
                    meshError = mag((estZ - Zi)/(Zi+VSMALL));

                    if(meshError > meshErrorOld)
                    {

                        nRestored++;
                        forAll(YCFD, ns)
                        {
                           YCFD[ns][CFDcelli] = YCFDOld[ns] ;
                        }
                        forAll(YOutputOld, ns)
                        {
                             Youtput[ns][CFDcelli]  = YOutputOld[ns];
                        }
                        sootOld = sootCFD[CFDcelli];
                        nsootOld = nsootCFD[CFDcelli];
                        fvCFDOld = fvCFD[CFDcelli];
                        estZ = estZOld;
                        pdfIntegral = pdfIntegralOld;
                        invPdfIntegral = 1.0/(pdfIntegral+VSMALL);


                    }
                    else
                    {
                        // do nothing
                    }

                    zErr[CFDcelli] = mag(estZ - Zi)/(Zi+VSMALL);
                    zFromBetaPDF[CFDcelli] = (estZ);

                }


            }



            if
            (
                mag(estZ - Zi)/(Zi+1e-3) > errMaxBetaPDF_
                ||
                pdfIntegral < VSMALL
            )
            {

                nWithPdfProblems++;

                estZ = interpolateXY(Zi, zInterp_, zInterp_);
                zErr[CFDcelli] = mag(estZ - Zi)/(Zi+VSMALL);
                zFromBetaPDF[CFDcelli] = (estZ);


                YCFD[fuelIndexCFD_][CFDcelli] = interpolateXY(Zi, zInterp_, virtualFuelZInterp_);
                YCFD[co2IndexCFD_][CFDcelli] = interpolateXY(Zi, zInterp_, virtualCO2ZInterp_);
                YCFD[coIndexCFD_][CFDcelli] = interpolateXY(Zi, zInterp_, virtualCOZInterp_);
                YCFD[h2oIndexCFD_][CFDcelli] = interpolateXY(Zi, zInterp_, virtualH2OZInterp_);
                YCFD[o2IndexCFD_][CFDcelli] = interpolateXY(Zi, zInterp_, virtualO2ZInterp_);
                YCFD[n2IndexCFD_][CFDcelli] = interpolateXY(Zi, zInterp_, virtualN2ZInterp_);
                YCFD[h2IndexCFD_][CFDcelli] = interpolateXY(Zi, zInterp_, virtualH2ZInterp_);

                YCFD[n2IndexCFD_][CFDcelli]
                                                =   1.0 -
                                                    (
                                                        YCFD[fuelIndexCFD_][CFDcelli] +
                                                        YCFD[co2IndexCFD_][CFDcelli] +
                                                        YCFD[h2oIndexCFD_][CFDcelli] +
                                                        YCFD[o2IndexCFD_][CFDcelli] +
                                                        YCFD[h2IndexCFD_][CFDcelli] +
                                                        YCFD[coIndexCFD_][CFDcelli]
                                                    );

                forAll(fcl_->outputSpecies(), ns)
                {
                    Youtput[ns][CFDcelli] = interpolateXY(Zi, zInterp_, YOutputInterp_[ns]);
                }

                if(integrateSootInBetaPDF_)
                {
                    sootCFD[CFDcelli] = interpolateXY(Zi, zInterp_, sootInterp_);
                    nsootCFD[CFDcelli] = interpolateXY(Zi, zInterp_, nsootInterp_);
                    fvCFD[CFDcelli] = interpolateXY(Zi, zInterp_, fvInterp_);
                }

            }
            else
            {
                nPdf++;

                mPDF += rhoCFD[CFDcelli]*Z[CFDcelli];

                {

                    YCFD[fuelIndexCFD_][CFDcelli] *= invPdfIntegral;
                    YCFD[co2IndexCFD_][CFDcelli] *= invPdfIntegral;
                    YCFD[h2oIndexCFD_][CFDcelli] *= invPdfIntegral;
                    YCFD[o2IndexCFD_][CFDcelli]  *= invPdfIntegral;
                    YCFD[n2IndexCFD_][CFDcelli]  *= invPdfIntegral;
                    YCFD[coIndexCFD_][CFDcelli]  *= invPdfIntegral;
                    YCFD[h2IndexCFD_][CFDcelli]  *= invPdfIntegral;

                    if(integrateSootInBetaPDF_)
                    {
                        sootCFD[CFDcelli] *= invPdfIntegral;
                        nsootCFD[CFDcelli] *= invPdfIntegral;
                        fvCFD[CFDcelli] *= invPdfIntegral;
                    }

                    YCFD[n2IndexCFD_][CFDcelli]
                                                =   1.0 -
                                                    (
                                                        YCFD[fuelIndexCFD_][CFDcelli] +
                                                        YCFD[co2IndexCFD_][CFDcelli] +
                                                        YCFD[h2oIndexCFD_][CFDcelli] +
                                                        YCFD[o2IndexCFD_][CFDcelli] +
                                                        YCFD[h2IndexCFD_][CFDcelli] +
                                                        YCFD[coIndexCFD_][CFDcelli]
                                                    );

                    forAll(fcl_->outputSpecies(), ns)
                    {
                        Youtput[ns][CFDcelli] *= invPdfIntegral;
                    }

                }
            }

        }
        else
        {

            scalar estZ = interpolateXY(Zi, zInterp_, zInterp_);

            //Info << "alpha = " << alpha << ", beta = " << beta << endl;

//            Info << "Zi = " << Zi << ", estZ = " << estZ << endl;

            zErr[CFDcelli] = mag(estZ - Zi)/(Zi+VSMALL);
            zFromBetaPDF[CFDcelli] = (estZ);

            YCFD[fuelIndexCFD_][CFDcelli] = interpolateXY(Zi, zInterp_, virtualFuelZInterp_);
            YCFD[co2IndexCFD_][CFDcelli] = interpolateXY(Zi, zInterp_, virtualCO2ZInterp_);
            YCFD[coIndexCFD_][CFDcelli] = interpolateXY(Zi, zInterp_, virtualCOZInterp_);
            YCFD[h2oIndexCFD_][CFDcelli] = interpolateXY(Zi, zInterp_, virtualH2OZInterp_);
            YCFD[o2IndexCFD_][CFDcelli] = interpolateXY(Zi, zInterp_, virtualO2ZInterp_);
            YCFD[n2IndexCFD_][CFDcelli] = interpolateXY(Zi, zInterp_, virtualN2ZInterp_);
            YCFD[h2IndexCFD_][CFDcelli] = interpolateXY(Zi, zInterp_, virtualH2ZInterp_);

            YCFD[n2IndexCFD_][CFDcelli]
                                                =   1.0 -
                                                    (
                                                        YCFD[fuelIndexCFD_][CFDcelli] +
                                                        YCFD[co2IndexCFD_][CFDcelli] +
                                                        YCFD[h2oIndexCFD_][CFDcelli] +
                                                        YCFD[o2IndexCFD_][CFDcelli] +
                                                        YCFD[h2IndexCFD_][CFDcelli] +
                                                        YCFD[coIndexCFD_][CFDcelli]
                                                    );

            forAll(fcl_->outputSpecies(), ns)
            {
                Youtput[ns][CFDcelli] = interpolateXY(Zi, zInterp_, YOutputInterp_[ns]);
            }

            if(integrateSootInBetaPDF_)
            {
                sootCFD[CFDcelli] = interpolateXY(Zi, zInterp_, sootInterp_);
                nsootCFD[CFDcelli] = interpolateXY(Zi, zInterp_, nsootInterp_);
                fvCFD[CFDcelli] = interpolateXY(Zi, zInterp_, fvInterp_);
            }

        }

    }

    if(writeBetaPDFStats_ && verbose_)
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

    if(verbose_)
    {
        volScalarField deltaZ = Z - zFromBetaPDF;

        scalar errFuelMass = (fvc::domainIntegrate(rhoCFD*deltaZ).value()) / (fvc::domainIntegrate(rhoCFD*Z).value() + SMALL);

        Info << "fuel mass from Z = " << fvc::domainIntegrate(rhoCFD*Z).value() * 1e6 << " mg " << endl;
        Info << "fuel mass from ZPDF = " << fvc::domainIntegrate(rhoCFD*zFromBetaPDF).value() * 1e6 << " mg " << endl;

        scalar massZ0 = 0;
        scalar massZ1 = 0;
        scalar massZ2 = 0;
        scalar massZ3 = 0;
        scalar massZ4 = 0;
        scalar massZ5 = 0;
        scalar massZ6 = 0;

        scalar massZpdf0 = 0;
        scalar massZpdf1 = 0;
        scalar massZpdf2 = 0;
        scalar massZpdf3 = 0;
        scalar massZpdf4 = 0;
        scalar massZpdf5 = 0;
        scalar massZpdf6 = 0;

        forAll(rhoCFD, celli)
        {
            if(Z[celli] < 0.01)
            {
                massZ0 += rhoCFD[celli]*Z[celli]*Z.mesh().V()[celli];
            }
            else if(Z[celli] >= 0.01 && Z[celli] < 0.03)
            {
                massZ1 += rhoCFD[celli]*Z[celli]*Z.mesh().V()[celli];
            }
            else if(Z[celli] >= 0.03 && Z[celli] < 0.05)
            {
                massZ2 += rhoCFD[celli]*Z[celli]*Z.mesh().V()[celli];
            }
            else if(Z[celli] >= 0.05 && Z[celli] < 0.07)
            {
                massZ3 += rhoCFD[celli]*Z[celli]*Z.mesh().V()[celli];
            }
            else if(Z[celli] >= 0.07 && Z[celli] < 0.1)
            {
                massZ4 += rhoCFD[celli]*Z[celli]*Z.mesh().V()[celli];
            }
            else if(Z[celli] >= 0.1 && Z[celli] < 0.15)
            {
                massZ5 += rhoCFD[celli]*Z[celli]*Z.mesh().V()[celli];
            }
            else if(Z[celli] >= 0.15 && Z[celli] < 1)
            {
                massZ6 += rhoCFD[celli]*Z[celli]*Z.mesh().V()[celli];
            }
        }

        forAll(rhoCFD, celli)
        {
            if(zFromBetaPDF[celli] < 0.01)
            {
                massZpdf0 += rhoCFD[celli]*zFromBetaPDF[celli]*Z.mesh().V()[celli];
            }
            else if(zFromBetaPDF[celli] >= 0.01 && zFromBetaPDF[celli] < 0.03)
            {
                massZpdf1 += rhoCFD[celli]*zFromBetaPDF[celli]*Z.mesh().V()[celli];
            }
            else if(zFromBetaPDF[celli] >= 0.03 && zFromBetaPDF[celli] < 0.05)
            {
                massZpdf2 += rhoCFD[celli]*zFromBetaPDF[celli]*Z.mesh().V()[celli];
            }
            else if(zFromBetaPDF[celli] >= 0.05 && zFromBetaPDF[celli] < 0.07)
            {
                massZpdf3 += rhoCFD[celli]*zFromBetaPDF[celli]*Z.mesh().V()[celli];
            }
            else if(zFromBetaPDF[celli] >= 0.07 && zFromBetaPDF[celli] < 0.1)
            {
                massZpdf4 += rhoCFD[celli]*zFromBetaPDF[celli]*Z.mesh().V()[celli];
            }
            else if(zFromBetaPDF[celli] >= 0.1 && zFromBetaPDF[celli] < 0.15)
            {
                massZpdf5 += rhoCFD[celli]*zFromBetaPDF[celli]*Z.mesh().V()[celli];
            }
            else if(zFromBetaPDF[celli] >= 0.15 && zFromBetaPDF[celli] < 1)
            {
                massZpdf6 += rhoCFD[celli]*zFromBetaPDF[celli]*Z.mesh().V()[celli];
            }
        }



        reduce(massZ0, sumOp<scalar>());
        reduce(massZ1, sumOp<scalar>());
        reduce(massZ2, sumOp<scalar>());
        reduce(massZ3, sumOp<scalar>());
        reduce(massZ4, sumOp<scalar>());
        reduce(massZ5, sumOp<scalar>());
        reduce(massZ6, sumOp<scalar>());

        reduce(massZpdf0, sumOp<scalar>());
        reduce(massZpdf1, sumOp<scalar>());
        reduce(massZpdf2, sumOp<scalar>());
        reduce(massZpdf3, sumOp<scalar>());
        reduce(massZpdf4, sumOp<scalar>());
        reduce(massZpdf5, sumOp<scalar>());
        reduce(massZpdf6, sumOp<scalar>());

        reduce(nLimitedSeg, sumOp<label>());
        reduce(nLimitedSegSup, sumOp<label>());
        reduce(nLimitedSegInf, sumOp<label>());

        Info << "nLimitedSeg = " << nLimitedSeg <<  ", nLimitedSegSup = "
                << nLimitedSegSup << ", nLimitedSegInf = " << nLimitedSegInf
                << ", nPDF = " << nPdf << ", nCorrected = " << nCorrected << ", nRestored = " << nRestored << endl;

        Info << "m0 = " << massZ0*1e6 << ", mpdf0 = " << massZpdf0*1e6 << ", delta = " << (massZ0-massZpdf0)/(massZ0+SMALL)*100. << "%" << endl;
        Info << "m1 = " << massZ1*1e6 << ", mpdf1 = " << massZpdf1*1e6 << ", delta = " << (massZ1-massZpdf1)/(massZ1+SMALL)*100. << "%" << endl;
        Info << "m2 = " << massZ2*1e6 << ", mpdf2 = " << massZpdf2*1e6 << ", delta = " << (massZ2-massZpdf2)/(massZ2+SMALL)*100. << "%" << endl;
        Info << "m3 = " << massZ3*1e6 << ", mpdf3 = " << massZpdf3*1e6 << ", delta = " << (massZ3-massZpdf3)/(massZ3+SMALL)*100. << "%" << endl;
        Info << "m4 = " << massZ4*1e6 << ", mpdf4 = " << massZpdf4*1e6 << ", delta = " << (massZ4-massZpdf4)/(massZ4+SMALL)*100. << "%" << endl;
        Info << "m5 = " << massZ5*1e6 << ", mpdf5 = " << massZpdf5*1e6 << ", delta = " << (massZ5-massZpdf5)/(massZ5+SMALL)*100. << "%" << endl;
        Info << "m6 = " << massZ6*1e6 << ", mpdf6 = " << massZpdf6*1e6 << ", delta = " << (massZ6-massZpdf6)/(massZ6+SMALL)*100. << "%" << endl;

        Info << "errFuelMass = " << errFuelMass*100. << "%" <<  "fuel mass from Z = " << fvc::domainIntegrate(rhoCFD*Z).value() * 1e6 << " mg " << endl;

    //    Pout << "End update" << endl;

    }
}



// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace surfaceFilmModels
} // End namespace regionModels
} // End namespace Foam

// ************************************************************************* //

