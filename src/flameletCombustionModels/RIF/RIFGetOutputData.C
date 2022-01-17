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

#include "RIF.H"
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

void RIF::getOutputSpecies
(
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& alphaField,
    const volScalarField& betaField,
    PtrList<volScalarField>& YoutputCFD,
    const wordList& outputNames
)
{
    getOutputSpeciesParallel(Z, Z2, alphaField, betaField, YoutputCFD, outputNames);
}


void RIF::getOutputSpeciesParallel
(
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& alphaField,
    const volScalarField& betaField,
    PtrList<volScalarField>& YoutputCFD,
    const wordList& outputNames
)
{


    Info << "Getting output species" << endl;

    PtrList<volScalarField> YoutputRIF(outputNames.size());

    forAll(YoutputRIF, kk)
    {
        if(regionMesh().foundObject<volScalarField>(outputNames[kk]))
        {
            YoutputRIF.set
            (
                kk,
                new volScalarField(regionMesh().lookupObject<volScalarField>(outputNames[kk]))
            );
        }
        else
        {
            FatalErrorIn("Field called ") << outputNames[kk] << " not found in flamelet domain" << abort(FatalError);
        }
    }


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

    PtrList<scalarField> YOutputPar(outputNames.size());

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
            Ypari[j] = YoutputRIF[kk][curCellZ];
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

    SortableList<scalar> Zsort(Zpar);

    scalarField zInterp(Zsort.size() + 2, 0.0);

    PtrList<scalarField> YOutputInterp(outputNames.size());

    forAll(YOutputInterp, kk)
    {
        YOutputInterp.set
        (
            kk,
            new scalarField(Zsort.size()+2, 0.0)
        );
    }

    {
        zInterp[0] = 0.0;
        zInterp[zInterp.size()-1] = 1.0;

        forAll(Zsort, i)
        {
            zInterp[i+1] = Zsort[i];
        }

        scalarField YOutputInterpFuel(outputNames.size(), 0.0);
        scalarField YOutputInterpOxi(outputNames.size(), 0.0);

        if(regionMesh().boundaryMesh()[fuelInletIndex_].size() > 0)
        {
            forAll(YOutputInterpFuel, fi)
            {
                YOutputInterpFuel[fi] = YoutputRIF[fi].boundaryField()[fuelInletIndex_][0];
            }
        }

        if(regionMesh().boundaryMesh()[airInletIndex_].size() > 0)
        {
            forAll(YOutputInterpOxi, fi)
            {
                YOutputInterpOxi[fi] = YoutputRIF[fi].boundaryField()[airInletIndex_][0];
            }

        }

        reduce(YOutputInterpFuel, sumOp<scalarField>());
        reduce(YOutputInterpOxi, sumOp<scalarField>());

        forAll(YOutputInterp, fi)
        {
            YOutputInterp[fi][0] = YOutputInterpOxi[fi];
            YOutputInterp[fi][YOutputInterp[fi].size() - 1] = YOutputInterpFuel[fi];
        }

        for(label iz = 0; iz < Zsort.size() ; iz++)
        {
            label curIndex = Zsort.indices()[iz];

            forAll(YOutputInterp, fi)
            {
                YOutputInterp[fi][iz+1] = YOutputPar[fi][curIndex];
            }

        }
    }

    PtrList<scalarField> YOutputForPDF(outputNames.size());

    forAll(YOutputForPDF, kk)
    {
        YOutputForPDF.set
        (
            kk,
            new scalarField(zArrayInterp_.size(), 0.0)
        );
    }

    if(useInterpolationForBetaPDFIntegration_)
    {
        forAll(zArrayInterp_, izi)
        {
            forAll(YOutputForPDF, ns)
            {
                YOutputForPDF[ns][izi] = interpolateXY(zArrayInterp_[izi], zInterp, YOutputInterp[ns]);
            }
        }
    }


    Info << "Computing output species" << endl;

    forAll(Z, CFDcelli)
    {

        const scalar& Zi = Z[CFDcelli];

        scalar Z2i = Z2[CFDcelli];

        scalar segZ2i = Z2i / (Zi * (1.0 - Zi) + SMALL);
        scalar alpha = alphaField[CFDcelli];
        scalar beta = betaField[CFDcelli];

        limitAlphaBeta(alpha, beta);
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

            scalar estZ = 0.0;

            scalar pdfIntegral = 0.0;

            label inertIndex = 0;

            scalar inertPrePDF = 0.0;

            scalar Yt = 0;

            forAll(YoutputCFD, ns)
            {
                YoutputCFD[ns][CFDcelli] = 0.0;
            }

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

                        forAll(YoutputCFD, ns)
                        {
                            YoutputCFD[ns][CFDcelli] += YoutputRIF[ns][RIFcelli] * dZ;
                        }

                    }
                }

            }
            else
            {
                #include "correctOutputSpeciesWithInterpolation.H"
            }

            bool success = true;

            scalar invPdfIntegral = 1.0/(pdfIntegral+VSMALL);

            estZ = estZ * invPdfIntegral;

            if(!useInterpolationForBetaPDFIntegration_)
            {

                scalar meshError = mag(estZ - Zi)/(Zi+1e-6);

                if(meshError > maxMeshError_)
                {

                    scalar meshErrorOld = meshError;
                    scalar estZOld = estZ;
                    scalar pdfIntegralOld = pdfIntegral;
                    estZ = 0;
                    pdfIntegral = 0;

                    inertIndex = 0;

                    inertPrePDF = 0.0;

                    scalarField YOutputOld(YoutputCFD.size(), 0);

                    forAll(YOutputOld, ns)
                    {
                        YOutputOld[ns] = YoutputCFD[ns][CFDcelli] ;
                    }

                    forAll(YoutputCFD, ns)
                    {
                        YoutputCFD[ns][CFDcelli] = 0;
                    }

                    #include "correctOutputSpeciesWithInterpolation.H"

                    invPdfIntegral = 1.0/(pdfIntegral+VSMALL);

                    estZ = estZ * invPdfIntegral;
                    meshError = mag((estZ - Zi)/(Zi+VSMALL));

                    if(meshError > meshErrorOld)
                    {
                        forAll(YOutputOld, ns)
                        {
                             YoutputCFD[ns][CFDcelli]  = YOutputOld[ns];
                        }
                    }

                }

            }

            if
            (
                mag(estZ - Zi)/(Zi+1e-6) > errMaxBetaPDF_
                ||
                pdfIntegral < VSMALL
            )
            {

                estZ = interpolateXY(Zi, zArrayInterp_, zArrayInterp_);

                forAll(outputSpeciesIndexes_, ns)
                {
                    label curSpeciesIndex = outputSpeciesIndexes_[ns];
                    YoutputCFD[ns][CFDcelli] = interpolateXY(Zi, zArrayInterp_, YOutputInterp[ns]);
                }

            }
            else
            {
                forAll(YoutputCFD, ns)
                {
                    YoutputCFD[ns][CFDcelli] *= invPdfIntegral;
                }
            }

        }
        else
        {

            scalar estZ = interpolateXY(Zi, zArrayInterp_, zArrayInterp_);

            forAll(YoutputCFD, ns)
            {
                YoutputCFD[ns][CFDcelli] = interpolateXY(Zi, zArrayInterp_, YOutputInterp[ns]);
            }
        }

    }

    forAll(YoutputCFD, ns)
    {
        Info << "END, " << outputNames[ns] << ", max = " << max(YoutputCFD[ns]).value() /*<< ", min = " << min(YoutputCFD[ns]).value()*/ << endl;
    }


}


void RIF::NOxReactionRate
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

    NOxReactionRateParallel
    (
        Z, Z2, alphaField, betaField, RRNOCFD, RRNOCFD, RRNOCFD
    );

}



void RIF::NOxReactionRateParallel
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


    Info << "Computing NOx reaction rate for flamelet " << flameletIndex_ << endl;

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
    label nInterpolated = 0;

    forAll(Z, CFDcelli)
    {

        const scalar& Zi = Z[CFDcelli];

        scalar Z2i = Z2[CFDcelli];

        scalar segZ2i = Z2i / (Zi * (1.0 - Zi) + SMALL);
        scalar alpha = alphaField[CFDcelli];
        scalar beta = betaField[CFDcelli];

        bool segLimitedSup = false;
        bool segLimitedInf = false;

        limitAlphaBeta(alpha, beta);

        Switch useClosest = false;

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
                Z2i = segZ2Min_ * Zi * (1 - Zi);
                alpha = Beta1(Zi, Z2i);
                beta = Beta2(Zi, Z2i);
            }
            else if(segZ2i > segZ2Max_)
            {
                segLimitedSup = true;
                nLimitedSegSup++;
                nLimitedSeg++;
                Z2i = segZ2Max_ * Zi * (1 - Zi);
                alpha = Beta1(Zi, Z2i);
                beta = Beta2(Zi, Z2i);
            }

            scalar estZ = 0.0;

            nInside++;

            scalar pdfIntegral = 0.0;

            label inertIndex = 0;

            scalar inertPrePDF = 0.0;

            scalar Yt = 0;

            RRNOCFD[CFDcelli] = 0.0;
            RRNO2CFD[CFDcelli] = 0.0;
            RRN2OCFD[CFDcelli] = 0.0;

            if(!useInterpolationForBetaPDFIntegration_)
            {

                forAll(rhoPar_, RIFcelli)
                {

                    scalar pdfValue =
                    useApproximatedPow_?
                    fastPdf(alpha, beta, Zpar_[RIFcelli])
                    :
                    pdf(alpha, beta, Zpar_[RIFcelli]);

                    if(pdfValue > VSMALL)
                    {
                        scalar dZ = pdfValue * volPar_[RIFcelli];

                        pdfIntegral += dZ;

                        estZ += Zpar_[RIFcelli] *  dZ;

                        RRNOCFD[CFDcelli] += RRNOPar_[RIFcelli] * dZ;
                        RRNO2CFD[CFDcelli] += RRNO2Par_[RIFcelli] * dZ;
                        RRN2OCFD[CFDcelli] += RRN2OPar_[RIFcelli] * dZ;
                    }
                }

            }
            else
            {

                nInterpolated++;

                #include "correctRRNOxWithInterpolation.H"

            }

            bool success = true;

            scalar invPdfIntegral = 1.0/(pdfIntegral+VSMALL);

            estZ = estZ * invPdfIntegral;

            if(!useInterpolationForBetaPDFIntegration_)
            {

                scalar meshError = mag(estZ - Zi)/(Zi+1e-6);

                if(meshError > maxMeshError_)
                {

                    scalar meshErrorOld = meshError;
                    scalar estZOld = estZ;
                    scalar pdfIntegralOld = pdfIntegral;
                    estZ = 0;
                    pdfIntegral = 0;

                    inertIndex = 0;

                    inertPrePDF = 0.0;

                    scalar RRNOOld  = RRNOCFD[CFDcelli];
                    RRNOCFD[CFDcelli] = 0;

                    scalar RRNO2Old  = RRNO2CFD[CFDcelli];
                    RRNO2CFD[CFDcelli] = 0;

                    scalar RRN2OOld  = RRN2OCFD[CFDcelli];
                    RRN2OCFD[CFDcelli] = 0;

                    #include "correctRRNOxWithInterpolation.H"

                    invPdfIntegral = 1.0/(pdfIntegral+VSMALL);

                    estZ = estZ * invPdfIntegral;
                    meshError = mag((estZ - Zi)/(Zi+VSMALL));

                    if(meshError > meshErrorOld)
                    {
                        RRNOCFD[CFDcelli]  = RRNOOld;
                        RRNO2CFD[CFDcelli]  = RRNO2Old;
                        RRN2OCFD[CFDcelli]  = RRN2OOld;
                    }

                }

            }



            if
            (
                mag(estZ - Zi)/(Zi+1e-6) > errMaxBetaPDF_
                ||
                pdfIntegral < VSMALL
            )
            {

                nWithPdfProblems++;


                estZ = interpolateXY(Zi, zInterp_, zInterp_);


                RRNOCFD[CFDcelli] = interpolateXY(Zi, zInterp_, RRNOInterp_);
                RRNO2CFD[CFDcelli] = interpolateXY(Zi, zInterp_, RRNO2Interp_);
                RRN2OCFD[CFDcelli] = interpolateXY(Zi, zInterp_, RRN2OInterp_);

            }
            else
            {
                nPdf++;


                if(!segLimitedInf && !segLimitedSup)
                {
                    RRNOCFD[CFDcelli] *= invPdfIntegral;
                    RRNO2CFD[CFDcelli] *= invPdfIntegral;
                    RRN2OCFD[CFDcelli] *= invPdfIntegral;
                }
                else
                {

                    scalar RRNOBetaPDF = 0;
                    RRNOBetaPDF = RRNOCFD[CFDcelli]*invPdfIntegral;

                    scalar RRNO2BetaPDF = 0;
                    RRNO2BetaPDF = RRNO2CFD[CFDcelli]*invPdfIntegral;

                    scalar RRN2OBetaPDF = 0;
                    RRN2OBetaPDF = RRN2OCFD[CFDcelli]*invPdfIntegral;

                    if(segLimitedInf)
                    {
                        scalar zHomog = Zi;
                        scalar segRatio = segZ2i/segZ2Min_;

                        scalar RRNOHomog = 0;
                        RRNOHomog = interpolateXY(Zi, zInterp_, RRNOInterp_);
                        RRNOCFD[CFDcelli] = RRNOHomog + (RRNOBetaPDF-RRNOHomog)*segRatio;

                        scalar RRNO2Homog = 0;
                        RRNO2Homog = interpolateXY(Zi, zInterp_, RRNO2Interp_);
                        RRNO2CFD[CFDcelli] = RRNO2Homog + (RRNO2BetaPDF-RRNO2Homog)*segRatio;

                        scalar RRN2OHomog = 0;
                        RRN2OHomog = interpolateXY(Zi, zInterp_, RRN2OInterp_);

                        RRN2OCFD[CFDcelli] = RRN2OHomog + (RRN2OBetaPDF-RRN2OHomog)*segRatio;
                    }
                    else
                    {

                        scalar segRatio = (segZ2i - 1.0)/(segZ2Max_ - 1.0);\

                        scalar RRNODishomog = 0;
                        RRNODishomog = Zi*interpolateXY(1.0, zInterp_, RRNOInterp_) + (1.0 - Zi)*interpolateXY(0.0, zInterp_, RRNOInterp_);
                        scalar RRNOBetaPDF = 0;
                        RRNOBetaPDF = RRNOCFD[CFDcelli]*invPdfIntegral;
                        RRNOCFD[CFDcelli] = RRNODishomog + (RRNOBetaPDF-RRNODishomog)*segRatio;

                        scalar RRNO2Dishomog = 0;
                        RRNO2Dishomog = Zi*interpolateXY(1.0, zInterp_, RRNO2Interp_) + (1.0 - Zi)*interpolateXY(0.0, zInterp_, RRNO2Interp_);
                        scalar RRNO2BetaPDF = 0;
                        RRNO2BetaPDF = RRNO2CFD[CFDcelli]*invPdfIntegral;
                        RRNO2CFD[CFDcelli] = RRNO2Dishomog + (RRNO2BetaPDF-RRNO2Dishomog)*segRatio;

                        scalar RRN2ODishomog = 0;
                        RRN2ODishomog = Zi*interpolateXY(1.0, zInterp_, RRN2OInterp_) + (1.0 - Zi)*interpolateXY(0.0, zInterp_, RRN2OInterp_);
                        scalar RRN2OBetaPDF = 0;
                        RRN2OBetaPDF = RRN2OCFD[CFDcelli]*invPdfIntegral;
                        RRN2OCFD[CFDcelli] = RRN2ODishomog + (RRN2OBetaPDF-RRN2ODishomog)*segRatio;

                    }
                }
            }

        }
        else
        {

            scalar estZ = interpolateXY(Zi, zInterp_, zInterp_);

            RRNOCFD[CFDcelli] = interpolateXY(Zi, zInterp_, RRNOInterp_);
            RRNO2CFD[CFDcelli] = interpolateXY(Zi, zInterp_, RRNO2Interp_);
            RRN2OCFD[CFDcelli] = interpolateXY(Zi, zInterp_, RRN2OInterp_);
        }

    }


    Info << "Computed NOx reaction rate for flamelet " << flameletIndex_ << endl;


}

void RIF::computeSootReactionRates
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
        "RIF::"
        "computeSootReactionRates("
        "const volScalarField& sootRR,"
        "const volScalarField& rhosFvRR,"
        "const volScalarField& cNpRR"
        ") const"
    );


}

void RIF::computeSootReactionRatesParallel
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

void RIF::getAverageMassFraction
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


    scalarField YoutputPar(globalZMeshSize, 0.0);
    scalarField Zpar(globalZMeshSize, 0.0);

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
        YoutputPar[j] = YoutputRIF[curCellZ];
        curCellZ++;
    }

    SortableList<scalar> Zsort(Zpar);

    reduce(YoutputPar, sumOp<scalarField>());


    scalarField YoutputInterp(zInterp_.size() + 2, 0);


    {

        scalar YoutputInterpFuel = 0.0;
        scalar YoutputInterpOxi = 0.0;

        if(regionMesh().boundaryMesh()[fuelInletIndex_].size() > 0)
        {
            YoutputInterpFuel = YoutputRIF.boundaryField()[fuelInletIndex_][0];
        }

        if(regionMesh().boundaryMesh()[airInletIndex_].size() > 0)
        {
            YoutputInterpOxi = YoutputRIF.boundaryField()[airInletIndex_][0];
        }

        reduce(YoutputInterpFuel, sumOp<scalar>());
        reduce(YoutputInterpOxi, sumOp<scalar>());

        YoutputInterp[0] = YoutputInterpOxi;
        YoutputInterp[YoutputInterp.size() - 1] = YoutputInterpFuel;

        for(label iz = 0; iz < Zsort.size() ; iz++)
        {
            label curIndex = Zsort.indices()[iz];
            YoutputInterp[iz+1] = YoutputPar[curIndex];
        }

    }

    scalarField YoutputForPDF(zArrayInterp_.size(), 0.0);

    if(useInterpolationForBetaPDFIntegration_)
    {
        forAll(zArrayInterp_, izi)
        {
            YoutputForPDF[izi] = interpolateXY(zArrayInterp_[izi], zInterp_, YoutputInterp);
        }
    }


    Info << "Computing output species" << endl;

    forAll(Z, CFDcelli)
    {

        const scalar& Zi = Z[CFDcelli];

        scalar Z2i = Z2[CFDcelli];

        scalar segZ2i = Z2i / (Zi * (1.0 - Zi) + SMALL);
        scalar alpha = alphaField[CFDcelli];
        scalar beta = betaField[CFDcelli];

        limitAlphaBeta(alpha, beta);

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

            scalar pdfIntegral = 0.0;

            label inertIndex = 0;

            scalar inertPrePDF = 0.0;

            scalar Yt = 0;

            YoutputCFD[CFDcelli] = 0.0;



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

                        YoutputCFD[CFDcelli] += YoutputRIF[RIFcelli] * dZ;


                    }
                }

            }
            else
            {



                for(label izi = 1; izi < zArrayInterp_.size() ; izi++)
                {

                    scalar deltaZ = (zArrayInterp_[izi] - zArrayInterp_[izi-1]);
                    scalar pdfPlus = pdf(alpha, beta, zArrayInterp_[izi]);

                    scalar pdfMinus = pdf(alpha, beta, zArrayInterp_[izi-1]);

                    estZ +=  0.5 *  deltaZ *
                    (
                        pdfPlus * zArrayInterp_[izi]
                       + pdfMinus * zArrayInterp_[izi-1]

                    );

                    YoutputCFD[CFDcelli] += 0.5 * deltaZ *
                    (
                        pdfPlus * YoutputForPDF[izi]
                      + pdfMinus * YoutputForPDF[izi-1]
                    );


                    pdfIntegral +=   0.5 *  deltaZ * (pdfPlus  + pdfMinus);

                }

            }


            bool success = true;

            scalar invPdfIntegral = 1.0/(pdfIntegral+VSMALL);

            estZ = estZ * invPdfIntegral;


            if
            (
                mag(estZ - Zi)/(Zi+1e-6) > errMaxBetaPDF_
                ||
                pdfIntegral < VSMALL
            )
            {

                estZ = interpolateXY(Zi, zInterp_, zInterp_);

                YoutputCFD[CFDcelli] = interpolateXY(Zi, zInterp_, YoutputInterp);


            }
            else
            {
                YoutputCFD[CFDcelli] *= invPdfIntegral;

            }


        }
        else
        {

            scalar estZ = interpolateXY(Zi, zInterp_, zInterp_);
            YoutputCFD[CFDcelli] = interpolateXY(Zi, zInterp_, YoutputInterp);

        }

    }

}

///

void RIF::updateRRSpecies
(
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& alphaField,
    const volScalarField& betaField,
    PtrList<volScalarField>& RRiCFD
) const
{
    return updateRRSpeciesParallel(Z, Z2, alphaField, betaField, RRiCFD);
}


void RIF::updateRRSpeciesParallel
(
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& alphaField,
    const volScalarField& betaField,
    PtrList<volScalarField>& RRiCFD
) const
{

    const volScalarField& rhoCFD = Z.mesh().lookupObject<volScalarField>("rho");

    Info << "Computing species reaction rates for flamelet " << flameletIndex_ << endl;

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
        scalar alpha = alphaField[CFDcelli];
        scalar beta = betaField[CFDcelli];

        bool segLimitedSup = false;
        bool segLimitedInf = false;

        //limitAlphaBeta(alpha, beta);

        Switch useClosest = false;
        label calcMethod = -1;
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
                Z2i = segZ2Min_ * Zi * (1 - Zi);
                alpha = Beta1(Zi, Z2i);
                beta = Beta2(Zi, Z2i);
            }
            else if(segZ2i > segZ2Max_)
            {
                segLimitedSup = true;
                nLimitedSegSup++;
                nLimitedSeg++;
                Z2i = segZ2Max_ * Zi * (1 - Zi);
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

            forAll(RRSpeciesIndexes_, ns)
            {
                RRiCFD[ns][CFDcelli] = 0;
            }

            scalar zAtPMax = (alpha - 1.0)/(alpha + beta - 2);

            zAtPMax = max(SMALL, zAtPMax);

            scalar betaMax = GREAT;

            if((zAtPMax > SMALL) && (zAtPMax < 1.0-SMALL))
            {
                betaMax =
                            useApproximatedPow_?
                            fastPdf(alpha, beta, zAtPMax)
                            :
                            pdf(alpha, beta, zAtPMax);
            }

            scalar zMinForIntegral = 0;
            scalar zMaxForIntegral = 1.0;

         /*    if((zAtPMax > SMALL) && (zAtPMax < 1.0-SMALL))
            {
                zMinForIntegral = pow(1e-5*betaMax, 1.0 / (alpha -1));
            }
            if((zAtPMax > SMALL) && (zAtPMax < 1.0-SMALL))
            {
                zMaxForIntegral = 1.0 - pow(1e-5*betaMax, 1.0 / (beta -1));
            }*/ //still needed?

            //Pout << "zMinForIntegral = " << zMinForIntegral << ", zMaxForIntegral = " << zMaxForIntegral << ", Z = " << Zi << endl;

            if(!useInterpolationForBetaPDFIntegration_)
            {

                forAll(rhoPar_, RIFcelli)
                {
                    if(Zpar_[RIFcelli] < zMaxForIntegral && Zpar_[RIFcelli] > zMinForIntegral)
                    {
                        scalar pdfValue =
                        useApproximatedPow_?
                        fastPdf(alpha, beta, Zpar_[RIFcelli])
                        :
                        pdf(alpha, beta, Zpar_[RIFcelli]);

                        if(pdfValue > VSMALL)
                        {
                            scalar dZ = pdfValue * volPar_[RIFcelli];

                            pdfIntegral += dZ;

                            estZ += Zpar_[RIFcelli] *  dZ;

                            forAll(RRSpeciesIndexes_, ns)
                            {
                                //label curSpeciesIndex = outputSpeciesIndexes_[ns];
                                RRiCFD[ns][CFDcelli] += RRSpeciesPar_[ns][RIFcelli] * dZ;
                            }

                        }
                    }
                }

            }
            else
            {
                #include "correctRRSpeciesWithInterpolation.H"
            }

            bool success = true;

            scalar invPdfIntegral = 1.0/(pdfIntegral+VSMALL);

            estZ = estZ * invPdfIntegral;

            if(!useInterpolationForBetaPDFIntegration_)
            {

                scalar meshError = mag(estZ - Zi)/(Zi+1e-6);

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

                    scalarField RRSpeciesOld(RRSpeciesIndexes_.size(), 0);
                    forAll(RRSpeciesOld, ns)
                    {
                        RRSpeciesOld[ns] = RRiCFD[ns][CFDcelli] ;
                    }

                    forAll(RRSpeciesIndexes_, ns)
                    {
                        RRiCFD[ns][CFDcelli] = 0;
                    }

                    #include "correctRRSpeciesWithInterpolation.H"

                    invPdfIntegral = 1.0/(pdfIntegral+VSMALL);

                    estZ = estZ * invPdfIntegral;
                    meshError = mag((estZ - Zi)/(Zi+VSMALL));

                    if(meshError > meshErrorOld)
                    {

                        calcMethod = 1;

                        nRestored++;

                        forAll(RRiCFD, ns)
                        {
                             RRiCFD[ns][CFDcelli]  = RRSpeciesOld[ns];
                        }
                        estZ = estZOld;
                        pdfIntegral = pdfIntegralOld;
                        invPdfIntegral = 1.0/(pdfIntegral+VSMALL);
                    }
                    else
                    {

                        calcMethod = 0;
                    }

                }


            }



            if
            (
                mag(estZ - Zi)/(Zi+1e-6) > errMaxBetaPDF_
                ||
                pdfIntegral < VSMALL
            )
            {

                nWithPdfProblems++;

                calcMethod = 2;

                estZ = interpolateXY(Zi, zInterp_, zInterp_);

                forAll(RRSpeciesIndexes_, ns)
                {
                    RRiCFD[ns][CFDcelli] = interpolateXY(Zi, zInterp_, RRSpeciesInterp_[ns]);
                }


            }
            else
            {
                nPdf++;

                mPDF += rhoCFD[CFDcelli]*Z[CFDcelli];

//                if(!segLimitedInf && !segLimitedSup)
                {

                    calcMethod = 3;

                    forAll(RRSpeciesIndexes_, ns)
                    {
                        RRiCFD[ns][CFDcelli] *= invPdfIntegral;
                    }
                }
            }

        }
        else
        {

            calcMethod = 6;

            scalar estZ = interpolateXY(Zi, zInterp_, zInterp_);

            forAll(RRSpeciesIndexes_, ns)
            {
                RRiCFD[ns][CFDcelli] = interpolateXY(Zi, zInterp_, RRSpeciesInterp_[ns]);
            }
        }

    }

    forAll(RRiCFD, ns)
    {
        Info << "RRiCFD, max = " << max(RRiCFD[ns]).value() << ", min = " << min(RRiCFD[ns]).value() << endl;
    }

    Info << "Computed reaction rates for flamelet " << flameletIndex_ << endl;

}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace surfaceFilmModels
} // End namespace regionModels
} // End namespace Foam

// ************************************************************************* //

