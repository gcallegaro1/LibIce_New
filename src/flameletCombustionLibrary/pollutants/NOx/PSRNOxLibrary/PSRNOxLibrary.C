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

#include "PSRNOxLibrary.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "IFstream.H"
#include "SortableList.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

    defineTypeNameAndDebug(PSRNOxLibrary, 0);

    addToRunTimeSelectionTable
    (
        NOxLibrary,
        PSRNOxLibrary,
        dictionary
    );

}

const label PSRNOxLibrary::nDimensions_(4);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::PSRNOxLibrary::PSRNOxLibrary
(
    dictionary dict, const Time& T, const autoPtr<flameletCombustionLibrary>& fLibrary
)
:
    NOxLibrary(dict, T, fLibrary),
    libraryDict_(dict),

    masterDir_(fileName(libraryDict_.lookup("masterDir")).expand()),
    tableName_(libraryDict_.lookup("tableName")),
    PSRlibraryPath_(fileName(masterDir_/tableName_)),

    PSRTableName_(tableName_),
    PSRTime_
    (
        Time::controlDictName,
        masterDir_,
        PSRTableName_
    ),


    settingsFile_(PSRlibraryPath_/"tableProperties"),
    settingsDict_(settingsFile_),

    zInterval_(settingsDict_.lookup("zValues")),
    tInterval_(settingsDict_.lookup("tValues")),
    pInterval_(settingsDict_.lookup("pValues")),
    NOxInterval_(settingsDict_.lookup("NOxValues")),

    ZMin_(min(zInterval_)),
    ZMax_(max(zInterval_)),
    TMin_(min(tInterval_)),
    TMax_(max(tInterval_)),
    pMin_(min(pInterval_)),
    pMax_(max(pInterval_)),

    cInterval_(settingsDict_.lookup("cValues")),
    c2Interval_(fLibrary_->c2Interval()),
    z2Interval_(fLibrary_->z2Interval()),

    nZIntervals_(zInterval_.size()),
    nTIntervals_(tInterval_.size()),
    nPIntervals_(pInterval_.size()),
    cSize_(cInterval_.size()),
    nNOxIntervals_(NOxInterval_.size()),

    ZMinForNOx_(readScalar(settingsDict_.lookup("ZMinForNOx"))),
    ZMaxForNOx_(readScalar(settingsDict_.lookup("ZMaxForNOx"))),

    tableData_(3)

{

    Info << "Minimum mixture fraction for NOx = " << ZMinForNOx_ << endl;
    Info << "Maximum mixture fraction for NOx = " << ZMaxForNOx_ << endl;


    tableData_.set
    (
        0,
        new scalarIOList
        (
            IOobject
            (
                "NOxDotNO",
                PSRTime_.constant(),
                PSRTime_,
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
                "NOxDotPV",
                PSRTime_.constant(),
                PSRTime_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );

    IFstream NOxMaxStream(PSRlibraryPath_/"NOxMax");

    tableData_.set
    (
        2,
        new scalarIOList
        (
            IOobject
            (
                "NOxMax",
                PSRTime_.constant(),
                PSRTime_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );

    Info << "TABLE DATA SIZE = " << tableData_.size() << endl;

}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::PSRNOxLibrary::~PSRNOxLibrary()
{}

// * * * * * * * * * * * * * * Member functions * * * * * * * * * * * * * * //

Foam::volScalarField Foam::PSRNOxLibrary::NOxSourceFromC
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
            "PSRNOxLibrary::pvNOxFromC",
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

    PtrList<scalarField> dataIntervals(4);

    dataIntervals.set(0, cInterval_);
    dataIntervals.set(1, zInterval_);
    dataIntervals.set(2, tInterval_);
    dataIntervals.set(3, pInterval_);

    PtrList<scalarField> dataIntervalsNOx(4);

    dataIntervalsNOx.set(0, NOxInterval_);
    dataIntervalsNOx.set(1, zInterval_);
    dataIntervalsNOx.set(2, tInterval_);
    dataIntervalsNOx.set(3, pInterval_);

    forAll(Z, celli)
    {

        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi = min(max(Z[celli], ZMin_), ZMax_);
        scalar Tui = Tu[celli];

        scalar pi = min(max(p[celli], pMin_), pMax_);

        label ipPrev, ipNext;
        getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

        label icPrev, icNext;

        label izPrev, izNext;
        getClosestIndexes(izPrev, izNext, zi, zInterval_, ZMin_, ZMax_);

        label ituPrev, ituNext;
        getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);

        // multi-linear interpolation

        scalar pv0 = normalizedNOx[celli];
        scalar pv00 = normalizedNOx[celli];
        scalar pv1 = normalizedNOx[celli];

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
//            zi >= ZMinForNOx_
//            &&
//            zi <= ZMaxForNOx_
//            &&
            canIgnite
        )
        {

            getClosestIndexes(icPrev, icNext, ci, cInterval_, 0, 1);

            {
                scalar cMin = 0.0;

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
                    pi,
                    Tui,
                    zi,
                    pv0,
                    tableData_[MaxNOx],
                    dataIntervalsNOx,
                    NOxInterval_
                );

                scalar timeLeft = deltaT;
                scalar dPv1 = GREAT;

                scalar dtStep = deltaT/10.0;

                scalar preC1 = 0;
                scalar preC0 = 0;

                scalar curDt = deltaT/10.;

                label nSteps = 0;

                while(timeLeft > SMALL)
                {

                    getClosestIndexes(icPrev, icNext, ci, cInterval_, 0, 1);

                    label icPost = icNext;

                    if(icNext == icPrev)
                    {
                        icPost = icPrev+1;
                    }

                    scalar cDot = 0;

                    {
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
                            pi,
                            Tui,
                            zi,
                            cInterval_[icPrev],
                            tableData_[NOxDotPV],
                            dataIntervals,
                            cInterval_
                        );


                        scalar c1 = cInterval_[min(cInterval_.size()-1, icPost)];
                        scalar c0 = cInterval_[icPrev];

                        preC1 = c1;
                        preC0 = c0;

                        scalar pv1Star = pv0 + cDot * curDt;
//                        if(pv1Star > c1)
//                        {
//                            scalar dtStar = (c1-pv0)/max(cDot, VSMALL);
//                            curDt = min(timeLeft, max(1e-4*deltaT, dtStar));
//                        }

                    }

                    pv0 = pv1;
                    pv1 = pv1 + cDot * curDt;

                    pv1Normalized = pv1;

                    timeLeft -= curDt;

                    nSteps++;

                }

                {
                    pvDot[celli] = rho.oldTime()[celli]*(pv1 - pv00)*(cMax - cMin)/deltaT;
                }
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

    //Info << "NOxSourceFromC, max = " << max(pvDot).value() << ", min = " << min(pvDot).value() << endl;

    return pvDot;
}



Foam::volScalarField Foam::PSRNOxLibrary::NOxSourceFromNOx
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

    PtrList<scalarField> dataIntervals(4);

    dataIntervals.set(0, NOxInterval_);
    dataIntervals.set(1, zInterval_);
    dataIntervals.set(2, tInterval_);
    dataIntervals.set(3, pInterval_);

    forAll(Z, celli)
    {

        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi = min(max(Z[celli], ZMin_), ZMax_);
        scalar Tui = Tu[celli];
        scalar pi = min(max(p[celli], pMin_), pMax_);

        label ipPrev, ipNext;
        getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

        label icPrev, icNext;

        label izPrev, izNext;
        getClosestIndexes(izPrev, izNext, zi, zInterval_, ZMin_, ZMax_);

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
            zi >= ZMinForNOx_
            &&
            zi <= ZMaxForNOx_
            &&
            canIgnite
        )
        {

            getClosestIndexes(icPrev, icNext, pv1Normalized, NOxInterval_, 0, 1);

            {
                scalar cMin = 0.0;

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
                    pi,
                    Tui,
                    zi,
                    pv0,
                    tableData_[MaxNOx],
                    dataIntervals,
                    NOxInterval_
                );

                scalar timeLeft = deltaT;
                scalar cSize = NOxInterval_.size();
                scalar dPv1 = GREAT;

                scalar dtStep = deltaT/10.0;

                scalar preC1 = 0;
                scalar preC0 = 0;

                scalar curDt = deltaT;

                label nSteps = 0;

                while(timeLeft > SMALL)
                {

                    getClosestIndexes(icPrev, icNext, pv1Normalized, NOxInterval_, 0, 1);

                    label icPost = icNext;

                    if(icNext == icPrev)
                    {
                        icPost = icPrev+1;
                    }

                    scalar cDot = 0;

                    {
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
                            pi,
                            Tui,
                            zi,
                            NOxInterval_[icPrev],
                            tableData_[NOxDotNO],
                            dataIntervals,
                            NOxInterval_
                        );


                        scalar c1 = NOxInterval_[min(NOxInterval_.size()-1, icPost)];
                        scalar c0 = NOxInterval_[icPrev];

                        preC1 = c1;
                        preC0 = c0;

                        scalar pv1Star = pv0 + cDot * curDt;
                        if(pv1Star > c1)
                        {
                            scalar dtStar = (c1-pv0)/max(cDot, VSMALL);
                            curDt = min(timeLeft, max(deltaT, dtStar));
                        }

                    }

                    pv0 = pv1;
                    pv1 = pv1 + cDot * curDt;

                    pv1Normalized = pv1;

                    timeLeft -= curDt;

                    nSteps++;

                }

                pvDot[celli] = rho.oldTime()[celli]*(pv1 - pv00)*(cMax - cMin)/deltaT;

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

    //Info << "NOxSourceFromNOx, max = " << max(pvDot).value() << ", min = " << min(pvDot).value() << endl;

    return pvDot;
}



Foam::volScalarField Foam::PSRNOxLibrary::NOxMax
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
            "PSRNOxLibrary::NOxMax",
            Z.time().timeName(),
            Z.time(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    );

    volScalarField::Boundary& bmaxC = maxC.boundaryFieldRef();

    scalar maxPVS = -GREAT;
    scalar minPVS = GREAT;
    scalar cAtMaxPVS = 0;
    scalar ZATMaxPVS = 0;
    scalar TATMaxPVS = 0;

    scalar cAtMinPVS = 0;
    scalar ZATMinPVS = 0;
    scalar TATMinPVS = 0;

    PtrList<scalarField> dataIntervals(4);

    dataIntervals.set(0, NOxInterval_);
    dataIntervals.set(1, zInterval_);
    dataIntervals.set(2, tInterval_);
    dataIntervals.set(3, pInterval_);

    forAll(Z, celli)
    {

//        Pout << "1" << endl;
        scalar ci = min(max(normalizedNOx[celli], 0), 1.0);
        scalar zi = min(max(Z[celli], ZMin_), ZMax_);


        scalar Tui = Tu[celli];
        scalar pi = min(max(p[celli], pMin_), pMax_);

//        Pout << "2" << endl;


        label ipPrev, ipNext;
        getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

//        Pout << "3" << endl;

        label icPrev, icNext;

        label izPrev, izNext;
        getClosestIndexes(izPrev, izNext, zi, zInterval_, ZMin_, ZMax_);

        label ituPrev, ituNext;
        getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);
//        Pout << "4" << endl;

        // multi-linear interpolation

        scalar pv0 = ci;
        scalar pv1 = ci;

//        Pout << "5" << endl;

        scalar timeLeft = deltaT;
        scalar cSize = NOxInterval_.size();
        scalar dPv1 = GREAT;

        getClosestIndexes(icPrev, icNext, pv1, NOxInterval_, 0, 1);

//        Pout << "6" << endl;

        label icPost = icNext;

        if(icNext == icPrev)
        {
            icPost = icPrev+1;
        }

//        Pout << "7" << endl;

        scalar maxPV = 0;

        maxPV = multiLinearInterpolation
        (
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
            tableData_[MaxNOx],
            dataIntervals,
            NOxInterval_
        );

//        Pout << "8" << endl;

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
        /*
        else
        {
            Info << "NOxMax > 0" << endl;
            Info << "ZMin = " <<  fLibrary_->ZMinForLibrary() << ", zi = " << zi << endl;
            Info << "ZMax = " <<  fLibrary_->ZMaxForLibrary() << ", zi = " << zi << endl;
            Info << "TMin = " <<  fLibrary_->tMinForLibrary() << ", Tui = " << Tui << endl;
            Info << "ZMinForNOx = " <<  ZMinForNOx_ << ", zi = " << zi  << endl;
            Info << "ZMaxForNOx = " <<  ZMaxForNOx_ << ", zi = " << zi << endl;
        }
        */
    }

//    Pout << "boundaryField" << endl;

    forAll(Z.boundaryField(), patchi)
    {

        forAll(Z.boundaryField()[patchi], facei)
        {

            scalar ci = min(max(normalizedNOx.boundaryField()[patchi][facei], 0), 1.0);
            scalar zi = min(max(Z.boundaryField()[patchi][facei], ZMin_), ZMax_);
            scalar Tui = min(max(Tu.boundaryField()[patchi][facei], TMin_), TMax_);
            scalar pi = min(max(p.boundaryField()[patchi][facei], pMin_), pMax_);

            label ipPrev, ipNext;
            getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

            label icPrev, icNext;

            label izPrev, izNext;
            getClosestIndexes(izPrev, izNext, zi, zInterval_, ZMin_, ZMax_);

            label ituPrev, ituNext;
            getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);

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
                tableData_[MaxNOx],
                dataIntervals,
                NOxInterval_
            );

            bmaxC[patchi][facei] = maxPV;

        }

    }

//    Info << "NOxMax, max = " << max(maxC).value() << ", min = " << min(maxC).value() << endl;

//    Pout << "pre return" << endl;

    maxC.correctBoundaryConditions();

    return maxC;
}


Foam::scalar Foam::PSRNOxLibrary::interpolateCDot
(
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
    const scalarIOList& dataField,
    const PtrList<scalarField>& dataIntervals,
    const scalarField& pvArray
) const
{

    scalarField queryPoint(nDimensions_, 0);

    queryPoint[pressure] = p;
    queryPoint[mixtureFraction] = Z;
    queryPoint[temperature] = T;
    queryPoint[progressVariable] = c;

    #include "getDefinedNOxPSRIndexes.H"

    if(tableIndexesSize == 1)
    {
        // compute index and return exact point location
        label curIndexInTable = getTableFullIndex
        (
            ipPrev,
            itPrev,
            izPrev,
            icPrev,
            nTIntervals_,
            nZIntervals_,
            pvArray.size()
        );

        return dataField[curIndexInTable];
    }

    PtrList<labelList> fullIndexes(4);
    forAll(fullIndexes, i)
    {
        fullIndexes.set
        (
            i,
            new labelList(2, -1)
        );
    }

    fullIndexes[pressure][0] = ipPrev;
    fullIndexes[pressure][1] = ipNext;

    fullIndexes[mixtureFraction][0] = izPrev;
    fullIndexes[mixtureFraction][1] = izNext;

    fullIndexes[progressVariable][0] = icPrev;
    fullIndexes[progressVariable][1] = icNext;

    fullIndexes[temperature][0] = itPrev;
    fullIndexes[temperature][1] = itNext;

    scalar totalVolume = 1;

    forAll(activeCoord, i)
    {
        if(activeCoord[i])
        {

            label prev = fullIndexes[i][0];
            label next = fullIndexes[i][1];

            if(i == temperature && logTemperature_)
            {
                totalVolume *= mag(log(dataIntervals[i][prev]) - log(dataIntervals[i][next]));
            }
            else
            {
                totalVolume *= mag(dataIntervals[i][prev] - dataIntervals[i][next]);
            }

        }
    }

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
            nTIntervals_,
            nZIntervals_,
            pvArray.size()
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

    if(!logTime_)
    {
        return sum(weights*valueAtDataIndex)/totalVolume;
    }
    else
    {
        return exp(sum(weights*valueAtDataIndex)/totalVolume);
    }

}

Foam::scalar Foam::PSRNOxLibrary::multiLinearInterpolation
(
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
    const scalarIOList& dataField,
    const PtrList<scalarField>& dataIntervals,
    const scalarField& pvArray
) const
{

    scalarField queryPoint(nDimensions_, 0);

    queryPoint[pressure] = p;
    queryPoint[mixtureFraction] = Z;
    queryPoint[temperature] = T;
    queryPoint[progressVariable] = c;

    #include "getDefinedNOxPSRIndexesPVSource.H"

    if(tableIndexesSize == 1)
    {
        // compute index and return exact point location
        label curIndexInTable = getTableFullIndex
        (
            ipPrev,
            itPrev,
            izPrev,
            icPrev,
            nTIntervals_,
            nZIntervals_,
            pvArray.size()
        );

        return dataField[curIndexInTable];
    }

    #include "calcDefinedPSRNOxWeightsPVSource.H"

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
            nTIntervals_,
            nZIntervals_,
            pvArray.size()
        );

        valueAtDataIndex[i] = dataField[curIndexInTable];
    }

    scalar interpolatedValue = sum(weights*valueAtDataIndex)/totalVolume;

    return sum(weights*valueAtDataIndex)/totalVolume;

}

Foam::label Foam::PSRNOxLibrary::getTableFullIndex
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





