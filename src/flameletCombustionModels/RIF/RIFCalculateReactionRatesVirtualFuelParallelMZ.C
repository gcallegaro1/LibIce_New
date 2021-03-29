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

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


namespace Foam
{
namespace regionModels
{
namespace flameletCombustionModels
{

void RIF::MZUpdateChemicalCompositionParallelVirtualFuel
(
    const scalarField& Z,
    const scalarField& Z2,
    const scalarField& alphaField,
    const scalarField& betaField,
    label nActiveCells,
    PtrList<scalarField>& YCFD,
    PtrList<scalarField>& Youtput,
    const volScalarField& XSt,
    scalarField& sootCFD,
    scalarField& nsootCFD,
    scalarField& fvCFD,
    const wordList& speciesToIntegrate,
    const word& fuelName,
    const scalar& cFuel,
    const scalar& hFuel,
    const scalar& oFuel,
    const scalar& nFuel,
    const scalar& stoichiometricMixtureFraction
)
{

    scalarField YfuelTest = YCFD[0];
    YfuelTest = 0.0;


//    Pout << "pre getVirtualSpeciesComposition" << endl;
    getVirtualSpeciesComposition(cFuel, hFuel, oFuel, nFuel, stoichiometricMixtureFraction);
//    Pout << "post getVirtualSpeciesComposition" << endl;

    const volScalarField& sootRIF = RIFSoot_().soot();
    const volScalarField& nsootRIF = RIFSoot_().nsoot();
    const volScalarField& fvRIF = RIFSoot_().fv();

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

    PtrList<scalarField> Ypar(Y_.size());

    forAll(Ypar, kk)
    {
        Ypar.set
        (
            kk,
            new scalarField(globalZMeshSize, 0.0)
        );
    }

    scalarField Zpar(globalZMeshSize, 0.0);
    scalarField volPar(globalZMeshSize, 0.0);
    scalarField rhoPar(globalZMeshSize, 0.0);

    scalarField sootPar(globalZMeshSize, 0.0);
    scalarField nsootPar(globalZMeshSize, 0.0);
    scalarField fvPar(globalZMeshSize, 0.0);

    PtrList<scalarField> YOutputPar(outputSpeciesIndexes_.size());

    forAll(YOutputPar, kk)
    {
        YOutputPar.set
        (
            kk,
            new scalarField(globalZMeshSize, 0.0)
        );
    }

    label curProc = Pstream::myProcNo();

    label startLabel = 0;

    for(label j = 1; j <= curProc; j++)
    {
        startLabel += curSize[j-1];
    }

    label endLabel = startLabel + curSize[curProc];

    label curCellZ = 0;

    scalarField virtualFuelZPar(globalZMeshSize, 0.0);
    scalarField virtualCO2ZPar(globalZMeshSize, 0.0);
    scalarField virtualCOZPar(globalZMeshSize, 0.0);
    scalarField virtualH2OZPar(globalZMeshSize, 0.0);
    scalarField virtualO2ZPar(globalZMeshSize, 0.0);
    scalarField virtualN2ZPar(globalZMeshSize, 0.0);
    scalarField virtualH2ZPar(globalZMeshSize, 0.0);


    for(label j = startLabel; j < endLabel; j++)
    {

        Zpar[j] = regionMesh().C()[curCellZ].x();

        volPar[j] = regionMesh().V()[curCellZ];

        rhoPar[j] = rho_[curCellZ];
        sootPar[j] = sootRIF[curCellZ];
        nsootPar[j] = nsootRIF[curCellZ];
        fvPar[j] = fvRIF[curCellZ];

        virtualFuelZPar[j] = virtualFuelZ_[curCellZ];
        virtualCO2ZPar[j] = virtualCO2Z_[curCellZ];
        virtualCOZPar[j] = virtualCOZ_[curCellZ];
        virtualH2OZPar[j] = virtualH2OZ_[curCellZ];
        virtualO2ZPar[j] = virtualO2Z_[curCellZ];
        virtualN2ZPar[j] = virtualN2Z_[curCellZ];
        virtualH2ZPar[j] = virtualH2Z_[curCellZ];

        forAll(Ypar, kk)
        {
            scalarField& Ypari = Ypar[kk];
            Ypari[j] = Y_[kk][curCellZ];
        }

        curCellZ++;
    }

    reduce(Zpar, sumOp<scalarField>());
    reduce(rhoPar, sumOp<scalarField>());
    reduce(volPar, sumOp<scalarField>());
    reduce(sootPar, sumOp<scalarField>());
    reduce(nsootPar, sumOp<scalarField>());
    reduce(fvPar, sumOp<scalarField>());

    reduce(virtualFuelZPar, sumOp<scalarField>());
    reduce(virtualCO2ZPar, sumOp<scalarField>());
    reduce(virtualCOZPar, sumOp<scalarField>());
    reduce(virtualH2OZPar, sumOp<scalarField>());
    reduce(virtualO2ZPar, sumOp<scalarField>());
    reduce(virtualN2ZPar, sumOp<scalarField>());
    reduce(virtualH2ZPar, sumOp<scalarField>());

    forAll(Ypar, kk)
    {
        reduce(Ypar[kk], sumOp<scalarField>());
    }

    for(label kk = 0; kk < outputSpeciesIndexes_.size(); kk++)
    {
        YOutputPar[kk] = Ypar[outputSpeciesIndexes_[kk]];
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

    //Pout << "1" << endl;

//    forAll(Z, CFDcelli)
    for(label CFDcelli = 0; CFDcelli < nActiveCells; CFDcelli++)
    {

        // Calculate reaction rate for each cell in the CFD domain

        const scalar& Zi = Z[CFDcelli];

        const scalar Z2i = Z2[CFDcelli];

        const scalar& alpha = alphaField[CFDcelli];

        const scalar& beta = betaField[CFDcelli];


        if
        (
            (alpha > SMALL)
            &&
            (beta > SMALL)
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

            forAll(YCFD, ns)
            {
                YCFD[ns][CFDcelli] = 0.0;
            }

            forAll(outputSpeciesIndexes_, ns)
            {
                Youtput[ns][CFDcelli] = 0;
            }

            sootCFD[CFDcelli] = 0.0;
            nsootCFD[CFDcelli] = 0.0;
            fvCFD[CFDcelli] = 0.0;

            //Pout << "5" << endl;

            forAll(rhoPar, RIFcelli)
            {

                scalar zi = Zpar[RIFcelli];

                scalar pdfValue = pdf(alpha, beta, zi);

                scalar dZ = pdfValue * volPar[RIFcelli];

                pdfIntegral += dZ;

                estZ += zi *  dZ;

                YfuelTest[CFDcelli] += Ypar[fuelIndex_][RIFcelli] * dZ;

                YCFD[fuelIndexCFD_][CFDcelli] += virtualFuelZPar[RIFcelli] * dZ;
                YCFD[co2IndexCFD_][CFDcelli] += virtualCO2ZPar[RIFcelli] * dZ;
                YCFD[coIndexCFD_][CFDcelli] += virtualCOZPar[RIFcelli] * dZ;
                YCFD[h2oIndexCFD_][CFDcelli] += virtualH2OZPar[RIFcelli] * dZ;
                YCFD[o2IndexCFD_][CFDcelli] += virtualO2ZPar[RIFcelli] * dZ;
                YCFD[n2IndexCFD_][CFDcelli] += virtualN2ZPar[RIFcelli] * dZ;
                YCFD[h2IndexCFD_][CFDcelli] += virtualH2ZPar[RIFcelli] * dZ;

                forAll(outputSpeciesIndexes_, ns)
                {
                    label curSpeciesIndex = outputSpeciesIndexes_[ns];
                    Youtput[ns][CFDcelli] += YOutputPar[ns][RIFcelli] * dZ;
                }

                sootCFD[CFDcelli] += sootPar[RIFcelli] *  dZ;
                nsootCFD[CFDcelli] += nsootPar[RIFcelli] *  dZ;
                fvCFD[CFDcelli] += fvPar[RIFcelli] *  dZ;

            }

            //Pout << "6" << endl;

            bool success = true;

            scalar invPdfIntegral = 1.0/(pdfIntegral+VSMALL);

            //Pout << "7" << endl;

            estZ = estZ * invPdfIntegral;

            //Pout << "8" << endl;

            if
            (
                mag(estZ - Zi)/(Zi+VSMALL) > .1
                ||
                pdfIntegral < VSMALL
            )
            {

                //Pout << "Ex 1- 9" << endl;

                nWithPdfProblems++;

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

                //Pout << "Ex 1- 10" << endl;

                YfuelTest[CFDcelli] = Ypar[fuelIndex_][Zsort.indices()[curLabel]];

                YCFD[fuelIndexCFD_][CFDcelli] = virtualFuelZPar[Zsort.indices()[curLabel]];
                YCFD[co2IndexCFD_][CFDcelli] = virtualCO2ZPar[Zsort.indices()[curLabel]];
                YCFD[coIndexCFD_][CFDcelli] = virtualCOZPar[Zsort.indices()[curLabel]];
                YCFD[h2oIndexCFD_][CFDcelli] = virtualH2OZPar[Zsort.indices()[curLabel]];
                YCFD[o2IndexCFD_][CFDcelli] = virtualO2ZPar[Zsort.indices()[curLabel]];
                YCFD[n2IndexCFD_][CFDcelli] = virtualN2ZPar[Zsort.indices()[curLabel]];
                YCFD[h2IndexCFD_][CFDcelli] = virtualH2ZPar[Zsort.indices()[curLabel]];

                forAll(outputSpeciesIndexes_, ns)
                {
                    label curSpeciesIndex = outputSpeciesIndexes_[ns];
                    Youtput[ns][CFDcelli] = YOutputPar[ns][Zsort.indices()[curLabel]];
                }

                sootCFD[CFDcelli] = sootPar[Zsort.indices()[curLabel]];
                nsootCFD[CFDcelli] = nsootPar[Zsort.indices()[curLabel]];
                fvCFD[CFDcelli] = fvPar[Zsort.indices()[curLabel]];

                //Pout << "Ex 1- 11" << endl;

            }
            else
            {

                //Pout << "Ex 2- 12" << endl;

                nPdf++;

                YfuelTest[CFDcelli] *= invPdfIntegral;;
                YCFD[fuelIndexCFD_][CFDcelli] *= invPdfIntegral;
                YCFD[co2IndexCFD_][CFDcelli] *= invPdfIntegral;
                YCFD[h2oIndexCFD_][CFDcelli] *= invPdfIntegral;
                YCFD[o2IndexCFD_][CFDcelli]  *= invPdfIntegral;
                YCFD[n2IndexCFD_][CFDcelli]  *= invPdfIntegral;
                YCFD[coIndexCFD_][CFDcelli]  *= invPdfIntegral;
                YCFD[h2IndexCFD_][CFDcelli]  *= invPdfIntegral;

                sootCFD[CFDcelli] *= invPdfIntegral;
                nsootCFD[CFDcelli] *= invPdfIntegral;
                fvCFD[CFDcelli] *= invPdfIntegral;

                //Pout << "Ex 3- 13" << endl;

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

                //Pout << "Ex 3- 14" << endl;

                forAll(outputSpeciesIndexes_, ns)
                {
                    Youtput[ns][CFDcelli] *= invPdfIntegral;
                }

                //Pout << "Ex 3- 15" << endl;
            }

            if(!success)
            {

                //Pout << "Ex 4- 16" << endl;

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

                //Pout << "Ex 4- 17" << endl;

                YfuelTest[CFDcelli] = Ypar[fuelIndex_][Zsort.indices()[curLabel]];

                YCFD[fuelIndexCFD_][CFDcelli] = virtualFuelZPar[Zsort.indices()[curLabel]];
                YCFD[co2IndexCFD_][CFDcelli] = virtualCO2ZPar[Zsort.indices()[curLabel]];
                YCFD[coIndexCFD_][CFDcelli] = virtualCOZPar[Zsort.indices()[curLabel]];
                YCFD[h2oIndexCFD_][CFDcelli] = virtualH2OZPar[Zsort.indices()[curLabel]];
                YCFD[o2IndexCFD_][CFDcelli] = virtualO2ZPar[Zsort.indices()[curLabel]];
                YCFD[n2IndexCFD_][CFDcelli] = virtualN2ZPar[Zsort.indices()[curLabel]];
                YCFD[h2IndexCFD_][CFDcelli] = virtualH2ZPar[Zsort.indices()[curLabel]];

                //Pout << "Ex 4- 18" << endl;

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

                //Pout << "Ex 4- 19" << endl;

                forAll(outputSpeciesIndexes_, ns)
                {
                    label curSpeciesIndex = outputSpeciesIndexes_[ns];
                    Youtput[ns][CFDcelli] = YOutputPar[ns][Zsort.indices()[curLabel]];
                }

                //Pout << "Ex 4- 20" << endl;

                sootCFD[CFDcelli] = sootPar[Zsort.indices()[curLabel]];
                nsootCFD[CFDcelli] = nsootPar[Zsort.indices()[curLabel]];
                fvCFD[CFDcelli] = fvPar[Zsort.indices()[curLabel]];

            }


        }
        else
        {

            //Pout << "Ex 5- 21" << endl;

            //for(label ns = 0; ns < YCFD.size(); ns++)
            {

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
            //Pout << "Ex 5- 22" << endl;


                YfuelTest[CFDcelli] = Ypar[fuelIndex_][Zsort.indices()[curLabel]];

                YCFD[fuelIndexCFD_][CFDcelli] = virtualFuelZPar[Zsort.indices()[curLabel]];
                YCFD[co2IndexCFD_][CFDcelli] = virtualCO2ZPar[Zsort.indices()[curLabel]];
                YCFD[coIndexCFD_][CFDcelli] = virtualCOZPar[Zsort.indices()[curLabel]];
                YCFD[h2oIndexCFD_][CFDcelli] = virtualH2OZPar[Zsort.indices()[curLabel]];
                YCFD[o2IndexCFD_][CFDcelli] = virtualO2ZPar[Zsort.indices()[curLabel]];
                YCFD[n2IndexCFD_][CFDcelli] = virtualN2ZPar[Zsort.indices()[curLabel]];
                YCFD[h2IndexCFD_][CFDcelli] = virtualH2ZPar[Zsort.indices()[curLabel]];
            //Pout << "Ex 5- 23" << endl;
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
            //Pout << "Ex 5- 24" << endl;
                forAll(outputSpeciesIndexes_, ns)
                {
                    label curSpeciesIndex = outputSpeciesIndexes_[ns];
                    Youtput[ns][CFDcelli] = YOutputPar[ns][Zsort.indices()[curLabel]];
                }
            //Pout << "Ex 5- 25" << endl;

                sootCFD[CFDcelli] = sootPar[Zsort.indices()[curLabel]];
                nsootCFD[CFDcelli] = nsootPar[Zsort.indices()[curLabel]];
                fvCFD[CFDcelli] = fvPar[Zsort.indices()[curLabel]];

            }


        }

    }

    Info    << "nCells computed by pdf = " << nPdf
            << ", cells inside = " << nInside
            << ", cells w/o mass conservation = " << nNotMass
            << ", pct = " << scalar(nNotMass)/(scalar(nPdf)+SMALL)*100. << "%"
            << ", total cell size = " << Z.size() << endl;

    Info    << "nCells computed by pdf = " << nPdf
            << ", cells with PDF problems = " << nWithPdfProblems
            << ", cells where alpha or beta were reset = " << nAlphaOrBeta
            << ", maxPDFRemoved = " << maxPDFremoved
            << ", maxZinPDF = " << maxZinPDF
            << ", maxZRemoved = " << maxZremoved << endl;


//    Pout << "End update" << endl;


}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace surfaceFilmModels
} // End namespace regionModels
} // End namespace Foam

// ************************************************************************* //

