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
#include "simpleMatrix.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


namespace Foam
{
namespace regionModels
{
namespace flameletCombustionModels
{

void RIF::MZUpdateChemicalCompositionVirtualFuel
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


    getVirtualSpeciesComposition(cFuel, hFuel, oFuel, nFuel, stoichiometricMixtureFraction);

    Info << "Updating chemical composition" << endl;

    label nPdf = 0;
    label nInside = 0;
    label nNotMass = 0;
    label nWithPdfProblems = 0;
    label nAlphaOrBeta = 0;
    scalar maxPDFremoved = -GREAT;
    scalar maxZremoved = -GREAT;
    scalar maxZinPDF = -GREAT;

    const volScalarField& sootRIF = RIFSoot_().soot();
    const volScalarField& nsootRIF = RIFSoot_().nsoot();
    const volScalarField& fvRIF = RIFSoot_().fv();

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

                if(speciesToIntegrate[ns] == inertSpecie_)
                {
                    inertPrePDF = YCFD[ns][CFDcelli];
                }

                YCFD[ns][CFDcelli] = 0.0;

            }

            sootCFD[CFDcelli] = 0.0;
            nsootCFD[CFDcelli] = 0.0;
            fvCFD[CFDcelli] = 0.0;

            forAll(rho_, RIFcelli)
            {
                scalar zi = regionMesh().cellCentres()[RIFcelli].x();

                scalar pdfValue = pdf(alpha, beta, zi);

                pdfIntegral += pdfValue * regionMesh().V()[RIFcelli];

                estZ += zi *  pdfValue * regionMesh().V()[RIFcelli];

                sootCFD[CFDcelli] += sootRIF[RIFcelli] *  pdfValue * regionMesh().V()[RIFcelli];
                nsootCFD[CFDcelli] += nsootRIF[RIFcelli] *  pdfValue * regionMesh().V()[RIFcelli];
                fvCFD[CFDcelli] += fvRIF[RIFcelli] *  pdfValue * regionMesh().V()[RIFcelli];

                YfuelTest[CFDcelli] += pdfValue * Y_[fuelIndex_][RIFcelli] * regionMesh().V()[RIFcelli];;
                YCFD[fuelIndexCFD_][CFDcelli] += pdfValue * virtualFuelZ_[RIFcelli] * regionMesh().V()[RIFcelli];
                YCFD[co2IndexCFD_][CFDcelli] += pdfValue * virtualCO2Z_[RIFcelli] * regionMesh().V()[RIFcelli];
                YCFD[coIndexCFD_][CFDcelli] += pdfValue * virtualCOZ_[RIFcelli] * regionMesh().V()[RIFcelli];
                YCFD[h2oIndexCFD_][CFDcelli] += pdfValue * virtualH2OZ_[RIFcelli] * regionMesh().V()[RIFcelli];
                YCFD[o2IndexCFD_][CFDcelli] += pdfValue * virtualO2Z_[RIFcelli] * regionMesh().V()[RIFcelli];
                YCFD[n2IndexCFD_][CFDcelli] += pdfValue * virtualN2Z_[RIFcelli] * regionMesh().V()[RIFcelli];
                YCFD[h2IndexCFD_][CFDcelli] += pdfValue * virtualH2Z_[RIFcelli] * regionMesh().V()[RIFcelli];

//                YCFD[n2Index][CFDcelli] = 1.0 - (YCFD[fuelIndex_][CFDcelli] + YCFD[co2Index][CFDcelli] - YCFD[h2oIndex][CFDcelli] - YCFD[o2Index][CFDcelli]);

                forAll(outputSpeciesIndexes_, ns)
                {
                    label curSpeciesIndex = outputSpeciesIndexes_[ns];
                    Youtput[ns][CFDcelli] += pdfValue * Y_[curSpeciesIndex][RIFcelli] * regionMesh().V()[RIFcelli];
                }

//                Info << "output post" << endl;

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

                nWithPdfProblems++;

                YfuelTest[CFDcelli] = Y0air_[fuelIndex_] + Zi * ( Y0fuel_[fuelIndex_]  - Y0air_[fuelIndex_] );
                YCFD[fuelIndexCFD_][CFDcelli] = Y0air_[fuelIndex_] + Zi * ( Y0fuel_[fuelIndex_]  - Y0air_[fuelIndex_] );
                YCFD[co2IndexCFD_][CFDcelli] = Y0air_[co2Index_] + Zi * ( Y0fuel_[co2Index_]  - Y0air_[co2Index_] );
                YCFD[h2oIndexCFD_][CFDcelli] = Y0air_[h2oIndex_] + Zi * ( Y0fuel_[h2oIndex_]  - Y0air_[h2oIndex_] );
                YCFD[o2IndexCFD_][CFDcelli] = Y0air_[o2Index_] + Zi * ( Y0fuel_[o2Index_]  - Y0air_[o2Index_] );
                YCFD[n2IndexCFD_][CFDcelli] = Y0air_[n2Index_] + Zi * ( Y0fuel_[n2Index_]  - Y0air_[n2Index_] );
                YCFD[coIndexCFD_][CFDcelli] = Y0air_[coIndex_] + Zi * ( Y0fuel_[coIndex_]  - Y0air_[coIndex_] );
                YCFD[h2IndexCFD_][CFDcelli] = Y0air_[h2Index_] + Zi * ( Y0fuel_[h2Index_]  - Y0air_[h2Index_] );

                sootCFD[CFDcelli] = 0.0;
                nsootCFD[CFDcelli] = 0.0;
                fvCFD[CFDcelli] = 0.0;

                forAll(outputSpeciesIndexes_, ns)
                {
                    label curSpeciesIndex = outputSpeciesIndexes_[ns];
                    Youtput[ns][CFDcelli] = Y0air_[curSpeciesIndex] + Zi * ( Y0fuel_[curSpeciesIndex]  - Y0air_[curSpeciesIndex] );
                }


            }
            else
            {
                nPdf++;

                YfuelTest[CFDcelli] /= (pdfIntegral+VSMALL);
                YCFD[fuelIndexCFD_][CFDcelli] /= (pdfIntegral+VSMALL);
                YCFD[co2IndexCFD_][CFDcelli] /= (pdfIntegral+VSMALL);
                YCFD[h2oIndexCFD_][CFDcelli] /= (pdfIntegral+VSMALL);
                YCFD[o2IndexCFD_][CFDcelli]  /= (pdfIntegral+VSMALL);
                YCFD[n2IndexCFD_][CFDcelli]  /= (pdfIntegral+VSMALL);
                YCFD[coIndexCFD_][CFDcelli]  /= (pdfIntegral+VSMALL);
                YCFD[h2IndexCFD_][CFDcelli]  /= (pdfIntegral+VSMALL);

                sootCFD[CFDcelli] /= (pdfIntegral+VSMALL);
                nsootCFD[CFDcelli] /= (pdfIntegral+VSMALL);
                fvCFD[CFDcelli] /= (pdfIntegral+VSMALL);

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

                if(mag(1.0 - inertPrePDF/YCFD[n2Index_][CFDcelli]) > 0.2)
                {
                    nNotMass++;
                }

                forAll(outputSpeciesIndexes_, ns)
                {
                    Youtput[ns][CFDcelli] /= (pdfIntegral+VSMALL);
                }

            }

            if(!success)
            {

                YfuelTest[CFDcelli] = Y0air_[fuelIndex_] + Zi * ( Y0fuel_[fuelIndex_]  - Y0air_[fuelIndex_] );
                YCFD[fuelIndexCFD_][CFDcelli] = Y0air_[fuelIndex_] + Zi * ( Y0fuel_[fuelIndex_]  - Y0air_[fuelIndex_] );
                YCFD[co2IndexCFD_][CFDcelli] = Y0air_[co2Index_] + Zi * ( Y0fuel_[co2Index_]  - Y0air_[co2Index_] );
                YCFD[h2oIndexCFD_][CFDcelli] = Y0air_[h2oIndex_] + Zi * ( Y0fuel_[h2oIndex_]  - Y0air_[h2oIndex_] );
                YCFD[o2IndexCFD_][CFDcelli] = Y0air_[o2Index_] + Zi * ( Y0fuel_[o2Index_]  - Y0air_[o2Index_] );
                YCFD[n2IndexCFD_][CFDcelli] = Y0air_[n2Index_] + Zi * ( Y0fuel_[n2Index_]  - Y0air_[n2Index_] );
                YCFD[coIndexCFD_][CFDcelli] = Y0air_[coIndex_] + Zi * ( Y0fuel_[coIndex_]  - Y0air_[coIndex_] );
                YCFD[h2IndexCFD_][CFDcelli] = Y0air_[h2Index_] + Zi * ( Y0fuel_[h2Index_]  - Y0air_[h2Index_] );

                sootCFD[CFDcelli] = 0.0;
                nsootCFD[CFDcelli] = 0.0;
                fvCFD[CFDcelli] = 0.0;

                forAll(outputSpeciesIndexes_, ns)
                {
                    label curSpeciesIndex = outputSpeciesIndexes_[ns];
                    Youtput[ns][CFDcelli] = Y0air_[curSpeciesIndex] + Zi * ( Y0fuel_[curSpeciesIndex]  - Y0air_[curSpeciesIndex] );
                }

            }


        }
        else
        {

            // just for now. Use volPointInterpolation in the very near future... for a
            // correct evaluation of the species mass fraction also when combustion is
            // terminated.

            YfuelTest[CFDcelli] = Y0air_[fuelIndex_] + Zi * ( Y0fuel_[fuelIndex_]  - Y0air_[fuelIndex_] );

            YCFD[fuelIndexCFD_][CFDcelli] = Y0air_[fuelIndex_] + Zi * ( Y0fuel_[fuelIndex_]  - Y0air_[fuelIndex_] );
            YCFD[co2IndexCFD_][CFDcelli] = Y0air_[co2Index_] + Zi * ( Y0fuel_[co2Index_]  - Y0air_[co2Index_] );
            YCFD[h2oIndexCFD_][CFDcelli] = Y0air_[h2oIndex_] + Zi * ( Y0fuel_[h2oIndex_]  - Y0air_[h2oIndex_] );
            YCFD[o2IndexCFD_][CFDcelli] = Y0air_[o2Index_] + Zi * ( Y0fuel_[o2Index_]  - Y0air_[o2Index_] );
            YCFD[n2IndexCFD_][CFDcelli] = Y0air_[n2Index_] + Zi * ( Y0fuel_[n2Index_]  - Y0air_[n2Index_] );
            YCFD[coIndexCFD_][CFDcelli] = Y0air_[coIndex_] + Zi * ( Y0fuel_[coIndex_]  - Y0air_[coIndex_] );
            YCFD[h2IndexCFD_][CFDcelli] = Y0air_[h2Index_] + Zi * ( Y0fuel_[h2Index_]  - Y0air_[h2Index_] );

            forAll(outputSpeciesIndexes_, ns)
            {
                label curSpeciesIndex = outputSpeciesIndexes_[ns];
                Youtput[ns][CFDcelli] = Y0air_[curSpeciesIndex] + Zi * ( Y0fuel_[curSpeciesIndex]  - Y0air_[curSpeciesIndex] );
            }

            sootCFD[CFDcelli] = 0.0;
            nsootCFD[CFDcelli] = 0.0;
            fvCFD[CFDcelli] = 0.0;

            // Ensure mass conservation

            label inertIndex = 0;

            scalar Yt = 0;

            forAll(YCFD, ns)
            {
                if (speciesToIntegrate[ns] != inertSpecie_)
                {
                    Yt += YCFD[ns][CFDcelli];
                }
                else
                {
                    inertIndex = ns;
                }
            }

            YCFD[inertIndex][CFDcelli] = 1.0 - Yt;

        }

    }

    //Pout << "DebRifPar, proc = " << Pstream::myProcNo() << " , UPDATED chemical composition; t = " << Z.mesh().time().timeName() << endl;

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



    {

        Info << "max virtualFuelZ_ = " << max(virtualFuelZ_) << ", min = " << min(virtualFuelZ_) << endl;
        Info << "max virtualO2Z_ = " << max(virtualO2Z_) << ", min = " << min(virtualO2Z_) << endl;
        Info << "max virtualCO2Z_ = " << max(virtualCO2Z_) << ", min = " << min(virtualCO2Z_) << endl;
        Info << "max virtualCOZ_ = " << max(virtualCOZ_) << ", min = " << min(virtualCOZ_) << endl;
        Info << "max virtualH2OZ_ = " << max(virtualH2OZ_) << ", min = " << min(virtualH2OZ_) << endl;
        Info << "max virtualN2Z_ = " << max(virtualN2Z_) << ", min = " << min(virtualN2Z_) << endl;
        Info << "max virtualH2Z_ = " << max(virtualH2Z_) << ", min = " << min(virtualH2Z_) << endl;
    }

/*
    forAll(Youtput, kk)
    {
        Info << "max Youtput, name = " << Y_[outputSpeciesIndexes_[kk]].name() << ", value = " << max(Youtput[kk].internalField()) << endl;
        Info << "min Youtput, name = " << Y_[outputSpeciesIndexes_[kk]].name() << ", value = " <<  min(Youtput[kk].internalField()) << endl;
    }
*/

}


} // End namespace surfaceFilmModels
} // End namespace regionModels
} // End namespace Foam

// ************************************************************************* //

