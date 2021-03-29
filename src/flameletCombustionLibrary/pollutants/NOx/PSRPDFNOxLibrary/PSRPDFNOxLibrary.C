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

#include "PSRPDFNOxLibrary.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "IFstream.H"
#include "SortableList.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

    defineTypeNameAndDebug(PSRPDFNOxLibrary, 0);

    addToRunTimeSelectionTable
    (
        NOxLibrary,
        PSRPDFNOxLibrary,
        dictionary
    );

}

const label PSRPDFNOxLibrary::nDimensions_(6);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::PSRPDFNOxLibrary::PSRPDFNOxLibrary
(
    dictionary dict, const Time& T, const autoPtr<flameletCombustionLibrary>& fLibrary
)
:
    NOxLibrary(dict, T, fLibrary),
    libraryDict_(dict),

    masterDir_(fileName(libraryDict_.lookup("masterDir")).expand()),
    tableName_(libraryDict_.lookup("tableName")),
    PSRlibraryPath_(fileName(masterDir_/tableName_)),

    PSRPDFTableName_(tableName_),
    PSRPDFTime_
    (
        Time::controlDictName,
        masterDir_,
        PSRPDFTableName_
    ),

    settingsFile_(PSRlibraryPath_/"tableProperties"),
    settingsDict_(settingsFile_),


    zInterval_(fLibrary_->zInterval()),
    tInterval_(fLibrary_->tInterval()),
    pInterval_(fLibrary_->pInterval()),
    NOxInterval_(settingsDict_.lookup("NOxValues")),
    NOx2Interval_(scalarField(1,0)),

    cInterval_(fLibrary_->cInterval()),
    c2Interval_(fLibrary_->c2Interval()),
    z2Interval_(fLibrary_->z2Interval()),

    ZMin_(min(zInterval_)),
    ZMax_(max(zInterval_)),
    TMin_(min(tInterval_)),
    TMax_(max(tInterval_)),
    pMin_(min(pInterval_)),
    pMax_(max(pInterval_)),

    z2Min_(min(z2Interval_)),
    z2Max_(max(z2Interval_)),

    c2Min_(min(c2Interval_)),
    c2Max_(max(c2Interval_)),

    nZIntervals_(zInterval_.size()),
    nTIntervals_(tInterval_.size()),
    nPIntervals_(pInterval_.size()),
    cSize_(cInterval_.size()),
    nNOxIntervals_(NOxInterval_.size()),

    ZMinForNOx_(readScalar(settingsDict_.lookup("ZMinForNOx"))),
    ZMaxForNOx_(readScalar(settingsDict_.lookup("ZMaxForNOx"))),

    nZ2Intervals_(z2Interval_.size()),
    nC2Intervals_(c2Interval_.size()),

    segregationZ2OnNOx_(libraryDict_.lookup("segregationZ2OnNOx")),

    tableData_(3)

{

    tableData_.set
    (
        0,
        new scalarIOList
        (
            IOobject
            (
                "segregatedNOxDotNO",
                PSRPDFTime_.constant(),
                PSRPDFTime_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );

    tableData_.set
    (
        1,
        new scalarIOList
        (
            IOobject
            (
                "segregatedNOxDotPV",
                PSRPDFTime_.constant(),
                PSRPDFTime_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );

    tableData_.set
    (
        2,
        new scalarIOList
        (
            IOobject
            (
                "segregatedNOxMax",
                PSRPDFTime_.constant(),
                PSRPDFTime_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );

    Pout << "TABLE DATA SIZE = " << tableData_.size() << endl;

}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::PSRPDFNOxLibrary::~PSRPDFNOxLibrary()
{}

// * * * * * * * * * * * * * * Member functions * * * * * * * * * * * * * * //

Foam::volScalarField Foam::PSRPDFNOxLibrary::NOxSourceFromC
(
    const scalar& deltaT,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& ChiSt,
    const volScalarField& Tu,
    const volScalarField& p,
    const volScalarField& rho,
    const volScalarField& normalizedNOx,
    const PtrList<volScalarField>& Y,
    const volScalarField& h,
    volScalarField& Sh
) const
{

    volScalarField pvDot
    (
        IOobject
        (
            "PSRPDFNOxLibrary::NOxSourceFromC",
            Z.time().timeName(),
            Z.time(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("zero", dimDensity/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    scalar maxPVS = -GREAT;
    scalar minPVS = GREAT;
    scalar cAtMaxPVS = 0;
    scalar ZATMaxPVS = 0;
    scalar TATMaxPVS = 0;

    scalar cAtMinPVS = 0;
    scalar ZATMinPVS = 0;
    scalar TATMinPVS = 0;

    PtrList<scalarField> dataIntervals(6);

    dataIntervals.set(0, z2Interval_);
    dataIntervals.set(1, c2Interval_);
    dataIntervals.set(2, cInterval_);
    dataIntervals.set(3, zInterval_);
    dataIntervals.set(4, tInterval_);
    dataIntervals.set(5, pInterval_);

    PtrList<scalarField> dataIntervalsNOxMax(6);

    dataIntervalsNOxMax.set(0, z2Interval_);
    dataIntervalsNOxMax.set(1, NOx2Interval_);
    dataIntervalsNOxMax.set(2, NOxInterval_);
    dataIntervalsNOxMax.set(3, zInterval_);
    dataIntervalsNOxMax.set(4, tInterval_);
    dataIntervalsNOxMax.set(5, pInterval_);

    forAll(Z, celli)
    {

        scalar ci = min(max(C[celli], 0), 1);
        scalar zi = min(max(Z[celli], ZMin_), ZMax_);
//        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar Tui = Tu[celli];
        scalar pi = min(max(p[celli], pMin_), pMax_);

        scalar z2i = 0;
        if(segregationZ2OnNOx_)
        {
            z2i = min(max(Z2[celli], z2Min_), z2Max_);
        }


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

        // multi-linear interpolation

        scalar nox0 = normalizedNOx[celli];
        scalar nox00 = normalizedNOx[celli];
        scalar nox1 = normalizedNOx[celli];

        scalar pv0 = ci;
        scalar pv00 = ci;
        scalar pv1 = ci;

        bool canIgnite = true;

        if
        (
            zi > fLibrary_->ZMinForLibrary()
            &&
            zi < fLibrary_->ZMaxForLibrary()
            &&
            Tui > fLibrary_->tMinForLibrary() -1.0
            &&
            zi >= ZMinForNOx_
            &&
            zi <= ZMaxForNOx_
            &&
            canIgnite
        )
        {
            getClosestIndexes(icPrev, icNext, pv1, cInterval_, 0, 1);

            scalar cMin = 0.0;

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
                tableData_[MaxNOx],
                dataIntervalsNOxMax,
                NOxInterval_,
                NOx2Interval_
            );

            pv0 *= (cMax - cMin);
            pv0 += cMin;

            pv00 *= (cMax - cMin);
            pv00 += cMin;

            pv1 *= (cMax - cMin);
            pv1 += cMin;

            scalar timeLeft = deltaT;
            scalar cSize = cInterval_.size();
            scalar dPv1 = GREAT;

            scalar preC1 = 0;
            scalar preC0 = 0;

            scalar curDt = deltaT;
            label nSteps = 0;

            scalar pv1Normalized = pv1;

//            while(timeLeft > SMALL)
            scalar cDot = 0;
            {

                getClosestIndexes(icPrev, icNext,(pv1-cMin)/(max(VSMALL, cMax - cMin)), cInterval_, 0, 1);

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
                        tableData_[NOxDotPV],
                        dataIntervals,
                        cInterval_,
                        c2Interval_
                    );


                }

            }

            if(nSteps >= 2)
            {
                Pout << "pv source computed in " << nSteps << " steps"
                ", pv1 = " << (pv1-cMin)/(max(VSMALL, cMax - cMin)) <<
                ", pv0 = " << (pv00-cMin)/(max(VSMALL, cMax - cMin)) << ", zi = " << zi << endl;
            }

            pvDot[celli] = rho[celli]*cDot;

            // use non normalized data

            if(zi < fLibrary_->ZMinForLibrary())
            {
                pvDot[celli] = 0.0;
            }
            if(zi > fLibrary_->ZMaxForLibrary())
            {
                pvDot[celli] = 0.0;
            }
            if(Tui < fLibrary_->tMinForLibrary())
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

    Info << "END Foam::PSRPDFflameletLibrary::pvSource, max = " << max(pvDot).value() << ", min = " << min(pvDot).value() << endl;


    Pout << "min PVS = " << minPVS << ", at c = " << cAtMinPVS << ", Z = " << ZATMinPVS << ", T = " << TATMinPVS << endl;
    Pout << "max PVS = " << maxPVS << ", at c = " << cAtMaxPVS << ", Z = " << ZATMaxPVS << ", T = " << TATMaxPVS << endl;

    Pout << "Exit" << endl;

    return pvDot;


}



Foam::volScalarField Foam::PSRPDFNOxLibrary::NOxSourceFromNOx
(
    const scalar& deltaT,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& ChiSt,
    const volScalarField& Tu,
    const volScalarField& p,
    const volScalarField& rho,
    const PtrList<volScalarField>& Y,
    const volScalarField& h,
    volScalarField& Sh
) const
{
    volScalarField pvDot
    (
        IOobject
        (
            "PSRNOxLibrary::pvNOxFromNOx",
            Z.time().timeName(),
            Z.time(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("zero", dimDensity/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );


    scalar maxPVS = -GREAT;
    scalar minPVS = GREAT;
    scalar cAtMaxPVS = 0;
    scalar ZATMaxPVS = 0;
    scalar TATMaxPVS = 0;

    scalar cAtMinPVS = 0;
    scalar ZATMinPVS = 0;
    scalar TATMinPVS = 0;

    PtrList<scalarField> dataIntervals(6);

    dataIntervals.set(0, z2Interval_);
    dataIntervals.set(1, NOx2Interval_);
    dataIntervals.set(2, NOxInterval_);
    dataIntervals.set(3, zInterval_);
    dataIntervals.set(4, tInterval_);
    dataIntervals.set(5, pInterval_);

    forAll(Z, celli)
    {

        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi = min(max(Z[celli], ZMin_), ZMax_);

        scalar Tui = Tu[celli];
        scalar pi = min(max(p[celli], pMin_), pMax_);


        scalar z2i = 0;
        if(segregationZ2OnNOx_)
        {
            z2i = min(max(Z2[celli], z2Min_), z2Max_);
        }

        scalar c2i = 0;

        label ipPrev, ipNext;
        getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

        label icPrev, icNext;

        label izPrev, izNext;
        getClosestIndexes(izPrev, izNext, zi, zInterval_, ZMin_, ZMax_);

        label iz2Prev, iz2Next;
        getClosestIndexes(iz2Prev, iz2Next, z2i, z2Interval_, z2Min_, z2Max_);

        label ic2Prev = 0;
        label ic2Next = 0;

        label ituPrev, ituNext;
        getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);

        // multi-linear interpolation

        scalar pv0 = ci;
        scalar pv00 = ci;
        scalar pv1 = ci;

        scalar pv1Normalized = pv1;

        bool canIgnite = true;

        if
        (
            zi > fLibrary_->ZMinForLibrary()
            &&
            zi < fLibrary_->ZMaxForLibrary()
            &&
            Tui > fLibrary_->tMinForLibrary() -1.0
            &&
            canIgnite
        )
        {

            getClosestIndexes(icPrev, icNext, pv1Normalized, NOxInterval_, 0, 1);

            {
                scalar cMin = 0.0;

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
                    tableData_[MaxNOx],
                    dataIntervals,
                    NOxInterval_,
                    NOx2Interval_
                );

                scalar timeLeft = deltaT;
                scalar cSize = NOxInterval_.size();
                scalar dPv1 = GREAT;

                scalar dtStep = deltaT/10.0;

                scalar preC1 = 0;
                scalar preC0 = 0;

                scalar curDt = deltaT;

                label nSteps = 0;
                scalar cDot = 0;
                
                //while(timeLeft > SMALL)
                {

                    getClosestIndexes(icPrev, icNext, pv1Normalized, NOxInterval_, 0, 1);

                    label icPost = icNext;

                    if(icNext == icPrev)
                    {
                        icPost = icPrev+1;
                    }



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
                            tableData_[NOxDotNO],
                            dataIntervals,
                            NOxInterval_,
                            NOx2Interval_
                        );


                        scalar c1 = NOxInterval_[min(NOxInterval_.size()-1, icPost)];
                        scalar c0 = NOxInterval_[icPrev];

                        preC1 = c1;
                        preC0 = c0;

                        scalar pv1Star = pv0 + cDot * curDt;
                        if(pv1Star > c1)
                        {
                            scalar dtStar = (c1-pv0)/max(cDot, VSMALL);
                            curDt = min(timeLeft, max(1e-4*deltaT, dtStar));
                        }

                    }

                    pv0 = pv1;
                    pv1 = pv1 + cDot * curDt;

                    pv1Normalized = pv1;

                    timeLeft -= curDt;

                    nSteps++;

                }

//                pvDot[celli] = rho.oldTime()[celli]*(pv1 - pv00)*(cMax - cMin)/deltaT;
                pvDot[celli] = rho.oldTime()[celli]*cDot;

            }

        }

        if(zi < fLibrary_->ZMinForLibrary())
        {
            pvDot[celli] = 0.0;
        }
        if(zi > fLibrary_->ZMaxForLibrary())
        {
            pvDot[celli] = 0.0;
        }
        if(Tui < fLibrary_->tMinForLibrary())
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

    return pvDot;

}



Foam::volScalarField Foam::PSRPDFNOxLibrary::NOxMax
(
    const scalar& deltaT,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& normalizedNOx,
    const volScalarField& C2,
    const volScalarField& ChiSt,
    const volScalarField& Tu,
    const volScalarField& p,
    volScalarField& Sh
) const
{

    volScalarField maxC
    (
        IOobject
        (
            "PSRPDFNOxLibrary::NOxMax",
            Z.time().timeName(),
            Z.time(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    scalar maxPVS = -GREAT;
    scalar minPVS = GREAT;
    scalar cAtMaxPVS = 0;
    scalar ZATMaxPVS = 0;
    scalar TATMaxPVS = 0;

    scalar cAtMinPVS = 0;
    scalar ZATMinPVS = 0;
    scalar TATMinPVS = 0;

    PtrList<scalarField> dataIntervals(6);

    dataIntervals.set(0, z2Interval_);
    dataIntervals.set(1, NOx2Interval_);
    dataIntervals.set(2, NOxInterval_);
    dataIntervals.set(3, zInterval_);
    dataIntervals.set(4, tInterval_);
    dataIntervals.set(5, pInterval_);


    forAll(Z, celli)
    {

        scalar ci = min(max(normalizedNOx[celli], 0), 1);
        scalar zi = min(max(Z[celli], ZMin_), ZMax_);
//        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar Tui = Tu[celli];
        scalar pi = min(max(p[celli], pMin_), pMax_);

        scalar z2i = 0;
        if(segregationZ2OnNOx_)
        {
            z2i = min(max(Z2[celli], z2Min_), z2Max_);
        }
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

        // multi-linear interpolation

        scalar pv0 = ci;
        scalar pv1 = ci;

        scalar timeLeft = deltaT;
        scalar cSize = NOxInterval_.size();
        scalar dPv1 = GREAT;

        getClosestIndexes(icPrev, icNext, pv1, NOxInterval_, 0, 1);

        label icPost = icNext;

        if(icNext == icPrev)
        {
            icPost = icPrev+1;
        }

        scalar maxPV = 0;

        maxPV = multiLinearInterpolation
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
            tableData_[MaxNOx],
            dataIntervals,
            NOxInterval_,
            NOx2Interval_
        );

        maxC[celli] = maxPV;

        if
        (
            zi < fLibrary_->ZMinForLibrary()
            ||
            zi > fLibrary_->ZMaxForLibrary()
            ||
            Tui < fLibrary_->tMinForLibrary()
            ||
            zi < ZMinForNOx_
            ||
            zi > ZMaxForNOx_
        )
        {
            maxC[celli] = 0.0;
        }

    }

    maxC.correctBoundaryConditions();

    return maxC;
}



Foam::scalar Foam::PSRPDFNOxLibrary::interpolateCDot
(
    label ic2Prev,
    label ic2Next,
    label iz2Prev,
    label iz2Next,
    label icPrev,
    label icNext,
    label izPrev,
    label izNext,
    label itPrev,
    label itNext,
    label ipPrev,
    label ipNext,
    scalar p,
    scalar T,
    scalar Z,
    scalar c,
    scalar Z2,
    scalar c2,
    const scalarIOList& dataField,
    const PtrList<scalarField>& dataIntervals,
    const scalarField& pvArray,
    const scalarField& pv2Array
) const
{

    scalarField queryPoint(nDimensions_, 0);

    queryPoint[pressure] = p;
    queryPoint[mixtureFraction] = Z;
    queryPoint[temperature] = T;
    queryPoint[progressVariable] = c;
    queryPoint[segPV] = c2;
    queryPoint[segMF] = Z2;

    #include "getDefinedNOxPSRPDFIndexes.H"

    if(tableIndexesSize == 1)
    {
        // compute index and return exact point location
        label curIndexInTable = getTableFullIndex
        (
            ipPrev,
            itPrev,
            izPrev,
            icPrev,
            ic2Prev,
            iz2Prev,
            nTIntervals_,
            nZIntervals_,
            pvArray.size(),
            pv2Array.size(),
            nZ2Intervals_
        );
        return dataField[curIndexInTable];
    }

    #include "calcDefinedPSRPDFNOxWeights.H"

    scalarField weights(tableIndexes.size(), 1);
    scalarField valueAtDataIndex(tableIndexes.size()); //,0.0); prima era così

    forAll(weights, i)
    {
        forAll(activeCoord, j)
        {
            if(activeCoord[j])
            {
                if(j == temperature && logTemperature_)
                {
                    weights[i] *= mag(log(queryPoint[j]) - log(dataIntervals[j][oppositeIndexes[i][j]]));
                }
                else
                {
                    weights[i] *= mag(queryPoint[j] - dataIntervals[j][oppositeIndexes[i][j]]);
                }
            }
        }

        label curIndexInTable = getTableFullIndex
        (
            tableIndexes[i][pressure],
            tableIndexes[i][temperature],
            tableIndexes[i][mixtureFraction],
            tableIndexes[i][progressVariable],
            tableIndexes[i][segPV],
            tableIndexes[i][segMF],
            nTIntervals_,
            nZIntervals_,
            pvArray.size(),
            pv2Array.size(),
            nZ2Intervals_
        );

        if(!logTime_)
        {
            valueAtDataIndex[i] = dataField[curIndexInTable];
        }
        else
        {
            valueAtDataIndex[i] = log(max(dataField[curIndexInTable], 1e-10));
        }

    }

    scalar interpolatedValue = sum(weights*valueAtDataIndex)/totalVolume;

 //   Info << "interpolatedValue = " << interpolatedValue << endl;

    if(!logTime_)
    {
        return sum(weights*valueAtDataIndex)/totalVolume;
    }
    else
    {
        return exp(sum(weights*valueAtDataIndex)/totalVolume);
    }


}

Foam::scalar Foam::PSRPDFNOxLibrary::multiLinearInterpolation
(
    label ic2Prev,
    label ic2Next,
    label iz2Prev,
    label iz2Next,
    label icPrev,
    label icNext,
    label izPrev,
    label izNext,
    label itPrev,
    label itNext,
    label ipPrev,
    label ipNext,
    scalar p,
    scalar T,
    scalar Z,
    scalar c,
    scalar Z2,
    scalar c2,
    const scalarIOList& dataField,
    const PtrList<scalarField>& dataIntervals,
    const scalarField& pvArray,
    const scalarField& pv2Array
) const
{

    scalarField queryPoint(nDimensions_, 0);

    queryPoint[pressure] = p;
    queryPoint[mixtureFraction] = Z;
    queryPoint[temperature] = T;
    queryPoint[progressVariable] = c;
    queryPoint[segPV] = c2;
    queryPoint[segMF] = Z2;

    #include "getDefinedNOxPSRPDFIndexesPVSource.H"

    if(tableIndexesSize == 1)
    {
        // compute index and return exact point location
        label curIndexInTable = getTableFullIndex
        (
            ipPrev,
            itPrev,
            izPrev,
            icPrev,
            ic2Prev,
            iz2Prev,
            nTIntervals_,
            nZIntervals_,
            pvArray.size(),
            pv2Array.size(),
            nZ2Intervals_
        );
        return dataField[curIndexInTable];
    }

    #include "calcDefinedPSRPDFNOxWeightsPVSource.H"

    scalarField weights(tableIndexes.size(), 1);
    scalarField valueAtDataIndex(tableIndexes.size());

    forAll(weights, i)
    {
        forAll(activeCoord, j)
        {
            if(activeCoord[j])
            {
                if(j == temperature && logTemperature_)
                {
                    weights[i] *= mag(log(queryPoint[j]) - log(dataIntervals[j][oppositeIndexes[i][j]]));
                }
                else
                {
                    weights[i] *= mag(queryPoint[j] - dataIntervals[j][oppositeIndexes[i][j]]);
                }
            }
        }

        label curIndexInTable = getTableFullIndex
        (
            tableIndexes[i][pressure],
            tableIndexes[i][temperature],
            tableIndexes[i][mixtureFraction],
            tableIndexes[i][progressVariable],
            tableIndexes[i][segPV],
            tableIndexes[i][segMF],
            nTIntervals_,
            nZIntervals_,
            pvArray.size(),
            pv2Array.size(),
            nZ2Intervals_
        );

        valueAtDataIndex[i] = dataField[curIndexInTable];
    }

    scalar interpolatedValue = sum(weights*valueAtDataIndex)/totalVolume;

    return sum(weights*valueAtDataIndex)/totalVolume;


}

Foam::label Foam::PSRPDFNOxLibrary::getTableFullIndex
(
    label pIndex,
    label tIndex,
    label zIndex,
    label cIndex,
    label c2Index,
    label z2Index,
    label nTIntervals,
    label nZIntervals,
    label nCIntervals,
    label nC2Intervals,
    label nZ2Intervals
) const
{

    label fullI =   pIndex * (nTIntervals) * (nZIntervals) * (nCIntervals) * (nC2Intervals) * (nZ2Intervals)+
                    tIndex * (nZIntervals) * (nCIntervals) * (nC2Intervals) * (nZ2Intervals) +
                    zIndex * (nCIntervals) * (nC2Intervals) * (nZ2Intervals) +
                    cIndex * (nC2Intervals) * (nZ2Intervals) +
                    c2Index * (nZ2Intervals) +
                    z2Index;

    return fullI;

}


/*
Foam::label Foam::PSRPDFNOxLibrary::getTableFullIndex
(
    label pIndex,
    label tIndex,
    label zIndex,
    label cIndex,
    label nTIntervals,
    label nZIntervals,
    label cSize
) const
{

    label fullI =   pIndex * (nTIntervals) * (nZIntervals) * (cSize) +
                    tIndex * (nZIntervals) * (cSize)  +
                    zIndex * (cSize) +
                    cIndex;

    return fullI;

}
*/




