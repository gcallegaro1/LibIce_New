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

#include "PSRPDFflameletLibrary.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "IFstream.H"
#include "SortableList.H"
#include <algorithm>
#include <vector>


void Foam::PSRPDFflameletLibrary::RRi
(
    const scalar& deltaT,
    volScalarField& pvS,
    PtrList<volScalarField>& RRi,
    PtrList<volScalarField>& RROi,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& ChiSt,
    const volScalarField& Tu,
    const volScalarField& p,
    const volScalarField& rho,
    const PtrList<volScalarField>& Y
) const
{

    forAll(RRi,i)
    {
        forAll(RRi[i],celli)
        {
            RRi[i][celli] = 0.0;
        }
    }

    forAll(RROi, i)
    {
        forAll(RROi[i],celli)
        {
            RROi[i][celli] = 0.0;
        }
    }

    forAll(pvS, celli)
    {
        pvS[celli] = 0.0;
    }

    volScalarField::Internal& pvDotI =  pvS;

    scalarField& pvDot = pvDotI;

    forAll(Z, celli)
    {

        scalar ci = min(max(C[celli], 0), 1);
        scalar zi = min(max(Z[celli], ZMin_), ZMax_);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar pi = min(max(p[celli], pMin_), pMax_);

        scalar z2i = min(max(Z2[celli], z2Min_), z2Max_);
        scalar c2i = min(max(C2[celli], c2Min_), c2Max_);

        label ipPrev, ipNext;
        getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

        label icPrev, icNext;

        label izPrev, izNext;
        getClosestIndexes(izPrev, izNext, zi, zInterval_, ZMin_, ZMax_);

        label ituPrev, ituNext;
        getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);

        label iz2Prev, iz2Next;
        getClosestIndexes(iz2Prev, iz2Next, z2i, z2Interval_, z2Min_, z2Max_);

        label ic2Prev, ic2Next;
        getClosestIndexes(ic2Prev, ic2Next, c2i, c2Interval_, c2Min_, c2Max_);

        scalar pv0 = ci;
        scalar pv00 = ci;
        scalar pv1 = ci;

        scalarField deltaYi(RRi.size());
        scalarField deltaYOi(RROi.size());

        scalarField Yi0(RRi.size(), 0);
        scalarField YOi0(RROi.size(), 0);

        scalarField Yi1(RRi.size(), 0);
        scalarField YOi1(RROi.size(), 0);


        bool inTemperatureRange = false;
        if(!assumeMixingLine_ && Tui > TMin_)
        {
            inTemperatureRange = true;
        }
        if(assumeMixingLine_ && Tui > tMinForLibrary_)
        {
            inTemperatureRange = true;
        }

        if
        (
            zi > ZMinForLibrary_
            &&
            zi < ZMaxForLibrary_
            &&
            inTemperatureRange
        )
        {
            getClosestIndexes(icPrev, icNext, max(pv1, minCForCDot_), cInterval_, 0, 1);

            scalar cMin = multiLinearInterpolation
            (
                ic2Prev,
                ic2Next,
                iz2Prev,
                iz2Next,
                icPrev,
                icNext,
                izPrev,
                izNext,
                ituPrev,
                ituNext,
                ipPrev,
                ipNext,
                pi,
                Tui,
                zi,
                pv0,
                z2i,
                c2i,
                tableData_[tableData_.size() - 1]
            );

            scalar cMax = multiLinearInterpolation
            (
                ic2Prev,
                ic2Next,
                iz2Prev,
                iz2Next,
                icPrev,
                icNext,
                izPrev,
                izNext,
                ituPrev,
                ituNext,
                ipPrev,
                ipNext,
                pi,
                Tui,
                zi,
                pv0,
                z2i,
                c2i,
                tableData_[tableData_.size() - 2]
            );

            scalarField interpData = multiLinearInterpolation
            (
                ic2Prev,
                ic2Next,
                iz2Prev,
                iz2Next,
                icPrev,
                icNext,
                izPrev,
                izNext,
                ituPrev,
                ituNext,
                ipPrev,
                ipNext,
                pi,
                Tui,
                zi,
                pv0,
                z2i,
                c2i,
                tableData_
            );

            forAll(Yi0, i)
            {
                Yi0[i] = 0.0;
            }

            Yi0[fuelIndexes_[0]] = interpData[2+virtualIndexing::fuel];
            Yi0[o2Index_] = interpData[2+virtualIndexing::O2];
            Yi0[n2Index_] = interpData[2+virtualIndexing::N2];
            Yi0[co2Index_] = interpData[2+virtualIndexing::CO2];
            Yi0[h2oIndex_] = interpData[2+virtualIndexing::H2O];
            Yi0[h2Index_] = interpData[2+virtualIndexing::H2];
            Yi0[coIndex_] = interpData[2+virtualIndexing::CO];

            forAll(YOi0, i)
            {
                YOi0[i] = interpData[2+nVirtualSpecies+i];
            }


            pv0 *= (cMax - cMin);
            pv0 += cMin;

            pv00 *= (cMax - cMin);
            pv00 += cMin;

            pv1 *= (cMax - cMin);
            pv1 += cMin;

            scalar timeLeft = deltaT;
            //scalar cSize = cInterval_.size();
            //scalar dPv1 = GREAT;

            //scalar dtStep = deltaT/scalar(nSubCycles_);

            //scalar preC1 = 0;
            //scalar preC0 = 0;

            scalar curDt = deltaT;
            label nSteps = 0;

            //scalar pv1Normalized = pv1;

            while(timeLeft > SMALL)
            {

                getClosestIndexes(icPrev, icNext, max((pv1-cMin)/(max(VSMALL, cMax - cMin)), minCForCDot_), cInterval_, 0, 1);

                label icPost = icNext;

                if(icNext == icPrev)
                {
                    icPost = icPrev+1;
                }

                scalar cDot = 0;

                {


                    cDot = interpolateCDot
                    (
                        ic2Prev,
                        ic2Next,
                        iz2Prev,
                        iz2Next,
                        icPrev,
                        icNext,
                        izPrev,
                        izNext,
                        ituPrev,
                        ituNext,
                        ipPrev,
                        ipNext,
                        pi,
                        Tui,
                        zi,
                        cInterval_[icPrev],
                        z2i,
                        c2i,
                        tableData_[0] // modified
                    );

                    //Pout << "zi = " << zi << ", cDot = " << cDot << ", Tui = " << Tui << ", z2i = " << z2i << endl;

                    scalar c1 = cInterval_[min(cInterval_.size()-1, icPost)];
                    scalar c0 = cInterval_[icPrev];

                    //preC1 = c1;
                    //preC0 = c0;

                    c1 *= (cMax - cMin);
                    c1 += cMin;

                    c0 *= (cMax - cMin);
                    c0 += cMin;

                    scalar pv1Star = pv0 + cDot * curDt;
                    if(pv1Star > c1)
                    {
                        scalar dtStar = (c1-pv0)/max(cDot, SMALL);
                        curDt = min(timeLeft, max(ATOL_*deltaT, dtStar));
                    }

                }

                pv0 = pv1;
                pv1 = pv1 + cDot * curDt;

                timeLeft -= curDt;

                nSteps++;

            }

            scalar pv1Normalized = (pv1-cMin)/max(VSMALL, cMax - cMin);

            pvDot[celli] = rho[celli]*(pv1 - pv00)/deltaT;

            // use non normalized data

            if(zi < ZMinForLibrary_)
            {
                pvDot[celli] = 0.0;
            }
            if(zi > ZMaxForLibrary_)
            {
                pvDot[celli] = 0.0;
            }
            if(Tui < TMin_)
            {
                pvDot[celli] = 0.0;
            }
            if(pvDot[celli] < 0.0)
            {
                pvDot[celli] = 0.0;
            }

            getClosestIndexes(icPrev, icNext, max(pv1Normalized, minCForCDot_), cInterval_, 0, 1);

            scalarField interpData1 = multiLinearInterpolation
            (
                ic2Prev,
                ic2Next,
                iz2Prev,
                iz2Next,
                icPrev,
                icNext,
                izPrev,
                izNext,
                ituPrev,
                ituNext,
                ipPrev,
                ipNext,
                pi,
                Tui,
                zi,
                pv1Normalized,
                z2i,
                c2i,
                tableData_
            );

            forAll(Yi1, i)
            {
                Yi1[i] = 0.0;
            }

            Yi1[fuelIndexes_[0]] = interpData1[2+virtualIndexing::fuel];
            Yi1[o2Index_] = interpData1[2+virtualIndexing::O2];
            Yi1[n2Index_] = interpData1[2+virtualIndexing::N2];
            Yi1[co2Index_] = interpData1[2+virtualIndexing::CO2];
            Yi1[h2oIndex_] = interpData1[2+virtualIndexing::H2O];
            Yi1[h2Index_] = interpData1[2+virtualIndexing::H2];
            Yi1[coIndex_] = interpData1[2+virtualIndexing::CO];

            forAll(YOi1, i)
            {
                YOi1[i] = interpData1[2+nVirtualSpecies+i];
            }

            forAll(RRi, i)
            {
                RRi[i][celli] = rho.oldTime()[celli]*(Yi1[i] - Y[i][celli])/deltaT;
            }

            forAll(RROi, i)
            {
                RROi[i][celli] = rho.oldTime()[celli]*(YOi1[i] - YOi0[i])/deltaT;
            }


        }

    }


}


