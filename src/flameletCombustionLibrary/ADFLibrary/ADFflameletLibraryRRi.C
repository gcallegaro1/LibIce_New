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

#include "ADFflameletLibrary.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "IFstream.H"
#include "timeSelector.H"
#include "argList.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

void Foam::ADFflameletLibrary::RRi
(
    const scalar& deltaT,
    volScalarField& pvS,
    PtrList<volScalarField>& RRi,
    PtrList<volScalarField>& RROi,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& Chi,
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

        scalar Chii = min(max(Chi[celli], ChiMin_), ChiMax_);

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

        label iChiPrev, iChiNext;
        getClosestIndexes(iChiPrev, iChiNext, Chii, ChiInterval_, ChiMin_, ChiMax_);

        scalar pv0 = ci;
        scalar pv00 = ci;
        scalar pv1 = ci;


        scalarField deltaYi(RRi.size());
        scalarField deltaYOi(RROi.size());

        //scalarField Yi0(RRi.size(), 0);
        //scalarField YOi0(RROi.size(), 0);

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
                iChiPrev,
                iChiNext,
                ituPrev,
                ituNext,
                ipPrev,
                ipNext,
                pi,
                Tui,
                Chii,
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
                iChiPrev,
                iChiNext,
                ituPrev,
                ituNext,
                ipPrev,
                ipNext,
                pi,
                Tui,
                Chii,
                zi,
                pv0,
                z2i,
                c2i,
                tableData_[tableData_.size() - 2]
            );

            scalar pv1Normalized = pv1;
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


            while(timeLeft > SMALL)
            {

                curDt = min(timeLeft, (ATOL_*deltaT));
                
                getClosestIndexes(icPrev, icNext, max(pv1Normalized, minCForCDot_), cInterval_, 0, 1);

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
                        iChiPrev,
                        iChiNext,
                        ituPrev,
                        ituNext,
                        ipPrev,
                        ipNext,
                        pi,
                        Tui,
                        Chii,
                        zi,
                        cInterval_[icPrev],
                        z2i,
                        c2i,
                        tableData_[0] // modified
                    );

                    scalar c1 = cInterval_[min(cInterval_.size()-1, icPost)];
                    scalar c0 = cInterval_[icPrev];

                    //preC1 = c1;
                    //preC0 = c0;

                    c1 *= (cMax - cMin);
                    c1 += cMin;

                    c0 *= (cMax - cMin);
                    c0 += cMin;
                    
                    cDot *= (cMax - cMin);
                    
                    scalar pv1Star = pv0 + cDot * curDt;
                    if(pv1Star > c1)
                    {
                        scalar dtStar = (c1-pv0)/max(cDot, SMALL);
                        curDt = min(timeLeft, min(ATOL_*deltaT, dtStar));
                    }

                }

                pv0 = pv1;
                pv1 = pv1 + cDot * curDt;

                pv1Normalized = (pv1-cMin)/max(VSMALL, cMax - cMin);
                pv1Normalized = max(min(pv1Normalized, 1.0), 0.0);
                timeLeft -= curDt;

                nSteps++;

            }

           // pvDot[celli] = rho[celli]*(pv1 - pv00)*(cMax - cMin)/deltaT;
            pvDot[celli] = rho[celli]*(pv1 - pv00)/deltaT;
            // use non normalized data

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
                iChiPrev,
                iChiNext,
                ituPrev,
                ituNext,
                ipPrev,
                ipNext,
                pi,
                Tui,
                Chii,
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
            /*
            if(pvDot[celli] < minPVS)
            {
                minPVS = pvDot[celli];
                cAtMinPVS = ci;
                ZATMinPVS = zi;
                TATMinPVS = Tui;
            }

            if(pvDot[celli] > maxPVS)
            {
                maxPVS = pvDot[celli];
                cAtMaxPVS = ci;
                ZATMaxPVS = zi;
                TATMaxPVS = Tui;
            }
            */
        }
        else if(Z[celli] > 1e-3)
        {
            // compute reaction rate to account properly for the effects of fuel evaporation

            getClosestIndexes(icPrev, icNext, max(pv0, minCForCDot_), cInterval_, 0, 1);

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
                iChiPrev,
                iChiNext,
                ituPrev,
                ituNext,
                ipPrev,
                ipNext,
                pi,
                Tui,
                Chii,
                zi,
                pv0/(cMax - cMin),
                z2i,
                c2i,
                tableData_[tableData_.size() - 1] // modified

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
                iChiPrev,
                iChiNext,
                ituPrev,
                ituNext,
                ipPrev,
                ipNext,
                pi,
                Tui,
                Chii,
                zi,
                pv0,
                z2i,
                c2i,
                tableData_[tableData_.size() - 2] // modified
            );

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
                iChiPrev,
                iChiNext,
                ituPrev,
                ituNext,
                ipPrev,
                ipNext,
                pi,
                Tui,
                Chii,
                zi,
                pv0,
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
            
        }

    }

}

