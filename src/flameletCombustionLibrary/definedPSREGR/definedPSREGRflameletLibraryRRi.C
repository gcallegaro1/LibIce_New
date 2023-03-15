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

#include "definedPSREGRflameletLibrary.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "IFstream.H"
#include "SortableList.H"
#include <algorithm>
#include <vector>

void Foam::definedPSREGRflameletLibrary::RRi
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
    
    const volScalarField& egr = Z.mesh().lookupObject<volScalarField>(egrFieldName_);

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

    scalar maxPVS = -GREAT;
    scalar minPVS = GREAT;
    scalar cAtMaxPVS = 0;
    scalar ZATMaxPVS = 0;
    scalar TATMaxPVS = 0;

    scalar cAtMinPVS = 0;
    scalar ZATMinPVS = 0;
    scalar TATMinPVS = 0;

    scalarIOList nonNormalizedCdot
    (
        IOobject
        (
            "tauDly",
            PSRTime_.constant(),
            PSRTime_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        tableData_[0] * (tableData_[tableData_.size() - 2] - tableData_[tableData_.size() - 1]) // modified
    );


    forAll(Z, celli)
    {

        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi = min(max(Z[celli], ZMin_), ZMax_);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar pi = min(max(p[celli], pMin_), pMax_);
        scalar egri = min(max(egr[celli], egrMin_), egrMax_);

        label ipPrev, ipNext;
        getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

        label iegrPrev, iegrNext;
        getClosestIndexes(iegrPrev, iegrNext, egri, egrInterval_, egrMin_, egrMax_);

        label icPrev, icNext;

        label izPrev, izNext;
        getClosestIndexes(izPrev, izNext, zi, zInterval_, ZMin_, ZMax_);

        label ituPrev, ituNext;
        getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);

        // multi-linear interpolation

        scalar pv0 = ci;
        scalar pv00 = ci;
        scalar pv1 = ci;

        scalarField deltaYi(RRi.size());
        scalarField deltaYOi(RROi.size());

        //scalarField Yi0(RRi.size(), 0);
        //scalarField YOi0(RROi.size(), 0);

        scalarField Yi1(RRi.size(), 0);
        scalarField YOi1(RROi.size(), 0);

        scalar pv1Normalized = pv1;

        bool canIgnite = true;

        if(limitIgnitionRange_)
        {
            canIgnite = bool
            (
                (
                    (
                        zi > minZIgnitionRange_
                        &&
                        zi < maxZIgnitionRange_
                    )
                    ||
                    (
                        zi < minZIgnitionRange_
                        &&
                        zi > maxZIgnitionRange_
                        &&
                        ci > minCOutOfIgnitionRange_
                    )
                )
            );
        }

        if
        (
            zi > ZMinForLibrary_
            &&
            zi < ZMaxForLibrary_
            &&
            Tui > TMin_ -1.0
            &&
            Tui > tMinForLibrary_ -1.0
            &&
            canIgnite
        )
        {

            getClosestIndexes(icPrev, icNext, max(pv1Normalized, minCForCDot_), cInterval_, 0, 1);

            scalar cMin = multiLinearInterpolation
            (
                icPrev,
                icNext,
                izPrev,
                izNext,
                ituPrev,
                ituNext,
                ipPrev,
                ipNext,
                iegrPrev,
                iegrNext,
                egri,
                pi,
                Tui,
                zi,
                pv0,
                tableData_[tableData_.size() - 1] // modified
            );

            scalar cMax = multiLinearInterpolation
            (
                icPrev,
                icNext,
                izPrev,
                izNext,
                ituPrev,
                ituNext,
                ipPrev,
                ipNext,
                iegrPrev,
                iegrNext,
                egri,
                pi,
                Tui,
                zi,
                pv0,
                tableData_[tableData_.size() - 2] // modified
            );



            pv0 *= (cMax - cMin);
            pv00 *= (cMax - cMin);
            pv1 *= (cMax - cMin);

            scalar timeLeft = deltaT;
            scalar cSize = cInterval_.size();
            scalar dPv1 = GREAT;

            scalar dtStep = deltaT/10.0;

            scalar preC1 = 0;
            scalar preC0 = 0;

            scalar curDt = deltaT;

            label nSteps = 0;

            bool limitedDt = false;

            while(timeLeft > SMALL)
            {

               curDt = min(timeLeft, (ATOL_*deltaT));

               if(limitedDt)
               {
                   pv1Normalized += SMALL;
               }

               getClosestIndexes(icPrev, icNext, max(pv1Normalized, minCForCDot_), cInterval_, 0, 1);

               label icPost = icNext;

               if(icNext == icPrev)
               {
                   icPost = icPrev+1;
               }

               scalar cDot = 0;

               // TL old implementation interpolating the non-normalized source term

               cDot = interpolateCDot
               (
                    icPrev,
                    icNext,
                    izPrev,
                    izNext,
                    ituPrev,
                    ituNext,
                    ipPrev,
                    ipNext,
                    iegrPrev,
                    iegrNext,
                    egri,
                    pi,
                    Tui,
                    zi,
                    cInterval_[icPrev],
                    nonNormalizedCdot // modified
               );

               scalar c1 = cInterval_[min(cInterval_.size()-1, icPost)] * (cMax - cMin);
               scalar c0 = cInterval_[icPrev]  * (cMax - cMin);
               scalar pv1Star = pv0 + cDot * curDt;

               if(pv1Star > c1)
               {
                   limitedDt = true;
                   scalar dtStar = (c1-pv0)/max(cDot, VSMALL);
                   curDt = min(timeLeft, min(ATOL_*deltaT, dtStar));
               }
               //curDt = dtStep;

               pv0 = pv1;
               pv1 = pv1 + cDot * curDt;

               pv1Normalized = pv1/max(cMax-cMin, SMALL);
               pv1Normalized = max(min(pv1Normalized, 1.0), 0.0);

               timeLeft -= curDt;

               nSteps++;

           }

           pvDot[celli] = rho.oldTime()[celli]*(pv1 - pv00)/deltaT;

           if(useNormalizedC_)
           {
               pvDot[celli] = rho.oldTime()[celli]*(pv1 - pv00)/deltaT;
           }

            getClosestIndexes(icPrev, icNext, max(pv1Normalized, minCForCDot_), cInterval_, 0, 1);

            scalarField interpData1 = multiLinearInterpolation
            (
                icPrev,
                icNext,
                izPrev,
                izNext,
                ituPrev,
                ituNext,
                ipPrev,
                ipNext,
                iegrPrev,
                iegrNext,
                egri,
                pi,
                Tui,
                zi,
                pv1Normalized,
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
            
            /*
            forAll(RROi, i)
            {
                RROi[i][celli] = rho.oldTime()[celli]*(YOi1[i] - YOi0[i])/deltaT;
            }
            */

        }
        else if(Z[celli] > 1e-3)
        {
            // compute reaction rate to account properly for the effects of fuel evaporation

            getClosestIndexes(icPrev, icNext, max(pv1Normalized, minCForCDot_), cInterval_, 0, 1);

            scalar cMin = multiLinearInterpolation
            (
                icPrev,
                icNext,
                izPrev,
                izNext,
                ituPrev,
                ituNext,
                ipPrev,
                ipNext,
                iegrPrev,
                iegrNext,
                egri,
                pi,
                Tui,
                zi,
                pv0,
                tableData_[tableData_.size() - 1] // modified
            );

            scalar cMax = multiLinearInterpolation
            (
                icPrev,
                icNext,
                izPrev,
                izNext,
                ituPrev,
                ituNext,
                ipPrev,
                ipNext,
                iegrPrev,
                iegrNext,
                egri,
                pi,
                Tui,
                zi,
                pv0,
                tableData_[tableData_.size() - 2] // modified
            );

            scalarField interpData1 = multiLinearInterpolation
            (
                icPrev,
                icNext,
                izPrev,
                izNext,
                ituPrev,
                ituNext,
                ipPrev,
                ipNext,
                iegrPrev,
                iegrNext,
                egri,
                pi,
                Tui,
                zi,
                pv1Normalized,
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

    }

}



