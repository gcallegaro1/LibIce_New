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

#include "ADFParallelNOxLibrary.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "IFstream.H"
#include "SortableList.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

    defineTypeNameAndDebug(ADFParallelNOxLibrary, 0);

    addToRunTimeSelectionTable
    (
        NOxLibrary,
        ADFParallelNOxLibrary,
        dictionary
    );

}

const label ADFParallelNOxLibrary::nDimensions_(6);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::ADFParallelNOxLibrary::ADFParallelNOxLibrary
(
    dictionary dict, const Time& T, const autoPtr<flameletCombustionLibrary>& fLibrary
)
:
    NOxLibrary(dict, T, fLibrary),
    libraryDict_(dict),

    masterDir_(fileName(libraryDict_.lookup("masterDir")).expand()),
    tableName_(libraryDict_.lookup("tableName")),
    PSRlibraryPath_(fileName(masterDir_/tableName_)),

    ADFTableName_(tableName_),
    ADFTime_
    (
        Time::controlDictName,
        masterDir_,
        ADFTableName_
    ),

    settingsFile_(PSRlibraryPath_/"tableProperties"),
    settingsDict_(settingsFile_),

    parallelPropertiesFile_(PSRlibraryPath_/"parallelTableIntervals"),
    parallelPropertiesDict_(parallelPropertiesFile_),

    procPIntervalsForInterpolation_(parallelPropertiesDict_.lookup("procPIntervalsForInterpolation")),
    procTIntervalsForInterpolation_(parallelPropertiesDict_.lookup("procTIntervalsForInterpolation")),

    procPIntervals_(parallelPropertiesDict_.lookup("procPIntervals")),
    procTIntervals_(parallelPropertiesDict_.lookup("procTIntervals")),

    procPValuesForInterpolation_(parallelPropertiesDict_.lookup("procPValuesForInterpolation")),
    procTValuesForInterpolation_(parallelPropertiesDict_.lookup("procTValuesForInterpolation")),

    zInterval_(fLibrary_->zInterval()),

    tInterval_(procTIntervalsForInterpolation_[Pstream::myProcNo()]),
    pInterval_(procPIntervalsForInterpolation_[Pstream::myProcNo()]),
    ChiInterval_(fLibrary->ChiInterval()),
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

    ChiMin_(min(ChiInterval_)),
    ChiMax_(max(ChiInterval_)),

    z2Min_(min(z2Interval_)),
    z2Max_(max(z2Interval_)),

    c2Min_(min(c2Interval_)),
    c2Max_(max(c2Interval_)),

    nZIntervals_(zInterval_.size()),
    nTIntervals_(tInterval_.size()),
    nPIntervals_(pInterval_.size()),
    nChiIntervals_(ChiInterval_.size()),
    cSize_(cInterval_.size()),
    nNOxIntervals_(NOxInterval_.size()),

    ZMinForNOx_(readScalar(settingsDict_.lookup("ZMinForNOx"))),
    ZMaxForNOx_(readScalar(settingsDict_.lookup("ZMaxForNOx"))),

    nZ2Intervals_(z2Interval_.size()),
    nC2Intervals_(c2Interval_.size()),

    segregationZ2OnNOx_(libraryDict_.lookup("segregationZ2OnNOx")),

    tableData_(3)

{

    label np = Pstream::myProcNo();
    
    tableData_.set
    (
        0,
        new scalarIOList
        (
            IOobject
            (
                "ADFNOxDotNO-proc"+Foam::name(np),
                ADFTime_.constant(),
                ADFTime_,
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
                "ADFNOxDotPV-proc"+Foam::name(np),
                ADFTime_.constant(),
                ADFTime_,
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
                "ADFNOxMax-proc"+Foam::name(np),
                ADFTime_.constant(),
                ADFTime_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );

    Pout << "TABLE DATA SIZE = " << tableData_.size() << endl;

}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::ADFParallelNOxLibrary::~ADFParallelNOxLibrary()
{}

// * * * * * * * * * * * * * * Member functions * * * * * * * * * * * * * * //

Foam::volScalarField Foam::ADFParallelNOxLibrary::NOxSourceFromC
(
    const scalar& deltaT,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& Chi,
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
            "ADFParallelNOxLibrary::NOxSourceFromC",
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

    PtrList<scalarField> dataIntervals(nDimensions_);

    dataIntervals.set(0, cInterval_);
    dataIntervals.set(1, z2Interval_);
    dataIntervals.set(2, zInterval_);
    dataIntervals.set(3, ChiInterval_);
    dataIntervals.set(4, tInterval_);
    dataIntervals.set(5, pInterval_);

    PtrList<scalarField> dataIntervalsNOxMax(nDimensions_);

    dataIntervalsNOxMax.set(0, NOxInterval_);
    dataIntervalsNOxMax.set(1, z2Interval_);
    dataIntervalsNOxMax.set(2, zInterval_);
    dataIntervalsNOxMax.set(3, ChiInterval_);
    dataIntervalsNOxMax.set(4, tInterval_);
    dataIntervalsNOxMax.set(5, pInterval_);

    PtrList<PtrList<scalarField> > ZProc(Pstream::nProcs());
    PtrList<PtrList<scalarField> > Z2Proc(Pstream::nProcs());
    PtrList<PtrList<scalarField> > CProc(Pstream::nProcs());
    PtrList<PtrList<scalarField> > C2Proc(Pstream::nProcs());
    PtrList<PtrList<scalarField> > ChiProc(Pstream::nProcs());
    PtrList<PtrList<scalarField> > TuProc(Pstream::nProcs());
    PtrList<PtrList<scalarField> > pProc(Pstream::nProcs());

    #include "distributeCells.H"

    PtrList<PtrList<scalarField> > pvsProc(Pstream::nProcs());
    PtrList<PtrList<scalarField> > normalizedNOxProc(Pstream::nProcs());
    
    forAll(pvsProc, masterProci)
    {
        pvsProc.set
        (
            masterProci,
            new PtrList<scalarField>(Pstream::nProcs())
        );

        forAll(pvsProc[masterProci], slaveProci)
        {
            pvsProc[masterProci].set
            (
                slaveProci,
                new scalarField(0)
            );
        }

        normalizedNOxProc.set
        (
            masterProci,
            new PtrList<scalarField>(Pstream::nProcs())
        );

        forAll(normalizedNOxProc[masterProci], slaveProci)
        {
            normalizedNOxProc[masterProci].set
            (
                slaveProci,
                new scalarField(0)
            );
        }
        
        
    }

    forAll(Z, celli)
    {
        label masterIndex = Pstream::myProcNo();
        label curProcIndex = cellsToProc[celli];
        label curSize = pvsProc[masterIndex][curProcIndex].size();

        pvsProc[masterIndex][curProcIndex].setSize(curSize+1);
        pvsProc[masterIndex][curProcIndex][curSize] = pvDot[celli];

        normalizedNOxProc[masterIndex][curProcIndex].setSize(curSize+1);
        normalizedNOxProc[masterIndex][curProcIndex][curSize] = pvDot[celli];
    }

    for(label curProc = 0; curProc < Pstream::nProcs(); curProc++)
    {

        forAll(ZProc[Pstream::myProcNo()][curProc], celli)
        {

            scalar ci = min(max(CProc[Pstream::myProcNo()][curProc][celli], 0), 1);
            scalar zi = min(max(ZProc[Pstream::myProcNo()][curProc][celli], ZMin_), ZMax_);
            scalar Tui = TuProc[Pstream::myProcNo()][curProc][celli];
            scalar pi = min(max(pProc[Pstream::myProcNo()][curProc][celli], pMin_), pMax_);

            scalar z2i = min(max(Z2Proc[Pstream::myProcNo()][curProc][celli], z2Min_), z2Max_);
            scalar c2i = min(max(C2Proc[Pstream::myProcNo()][curProc][celli], c2Min_), c2Max_);

            scalar Chii = min(max(ChiProc[Pstream::myProcNo()][curProc][celli], ChiMin_), ChiMax_);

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

            // multi-linear interpolation

            scalar nox0 = normalizedNOxProc[Pstream::myProcNo()][curProc][celli];
            scalar nox00 = normalizedNOxProc[Pstream::myProcNo()][curProc][celli];
            scalar nox1 = normalizedNOxProc[Pstream::myProcNo()][curProc][celli];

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
                    tableData_[MaxNOx],
                    dataIntervalsNOxMax,
                    NOxInterval_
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
                            tableData_[NOxDotPV],
                            dataIntervals,
                            cInterval_
                        );


                    }

                }

                pvsProc[Pstream::myProcNo()][curProc][celli] = cDot;

                if(zi < fLibrary_->ZMinForLibrary())
                {
                    pvsProc[Pstream::myProcNo()][curProc][celli] = 0.0;
                }
                if(zi > fLibrary_->ZMaxForLibrary())
                {
                    pvsProc[Pstream::myProcNo()][curProc][celli] = 0.0;
                }
                if(Tui < fLibrary_->tMinForLibrary())
                {
                    pvsProc[Pstream::myProcNo()][curProc][celli] = 0.0;
                }


            }
        }

    }


    for(label curProc = 0; curProc < Pstream::nProcs(); curProc++)
    {
        if(curProc != Pstream::myProcNo())
        {
            OPstream zOut(Pstream::blocking, curProc);
            zOut << pvsProc[Pstream::myProcNo()][curProc];
        }
    }

    for(label curProc = 0; curProc < Pstream::nProcs(); curProc++)
    {
        if(curProc != Pstream::myProcNo())
        {
            IPstream fromzOut(Pstream::blocking, curProc);
            scalarField pvsFrom = (fromzOut);

            pvsProc[Pstream::myProcNo()][curProc] = pvsFrom;

        }
    }

    for(label curProc = 0; curProc < Pstream::nProcs(); curProc++)
    {
        forAll(cellLabelsInProcs[curProc], celli)
        {
            pvDot[cellLabelsInProcs[curProc][celli]] = pvsProc[Pstream::myProcNo()][curProc][celli];
        }
    }

    forAll(pvDot, celli)
    {
        pvDot[celli] = rho[celli]*pvDot[celli];
    }
        
    return pvDot;

}

Foam::volScalarField Foam::ADFParallelNOxLibrary::NOxSourceFromNOx
(
    const scalar& deltaT,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& Chi,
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

    PtrList<scalarField> dataIntervals(nDimensions_);

    dataIntervals.set(0, NOxInterval_);
    dataIntervals.set(1, z2Interval_);
    dataIntervals.set(2, zInterval_);
    dataIntervals.set(3, ChiInterval_);
    dataIntervals.set(4, tInterval_);
    dataIntervals.set(5, pInterval_);

    PtrList<PtrList<scalarField> > ZProc(Pstream::nProcs());
    PtrList<PtrList<scalarField> > Z2Proc(Pstream::nProcs());
    PtrList<PtrList<scalarField> > CProc(Pstream::nProcs());
    PtrList<PtrList<scalarField> > C2Proc(Pstream::nProcs());
    PtrList<PtrList<scalarField> > ChiProc(Pstream::nProcs());
    PtrList<PtrList<scalarField> > TuProc(Pstream::nProcs());
    PtrList<PtrList<scalarField> > pProc(Pstream::nProcs());

    #include "distributeCells.H"

    PtrList<PtrList<scalarField> > pvsProc(Pstream::nProcs());
    
    forAll(pvsProc, masterProci)
    {
        pvsProc.set
        (
            masterProci,
            new PtrList<scalarField>(Pstream::nProcs())
        );

        forAll(pvsProc[masterProci], slaveProci)
        {
            pvsProc[masterProci].set
            (
                slaveProci,
                new scalarField(0)
            );
        }
       
    }

    forAll(Z, celli)
    {
        label masterIndex = Pstream::myProcNo();
        label curProcIndex = cellsToProc[celli];
        label curSize = pvsProc[masterIndex][curProcIndex].size();

        pvsProc[masterIndex][curProcIndex].setSize(curSize+1);
        pvsProc[masterIndex][curProcIndex][curSize] = pvDot[celli];

    }

    for(label curProc = 0; curProc < Pstream::nProcs(); curProc++)
    {

        forAll(ZProc[Pstream::myProcNo()][curProc], celli)
        {

            scalar ci = min(max(CProc[Pstream::myProcNo()][curProc][celli], 0), 1);
            scalar zi = min(max(ZProc[Pstream::myProcNo()][curProc][celli], ZMin_), ZMax_);
            scalar Tui = TuProc[Pstream::myProcNo()][curProc][celli];
            scalar pi = min(max(pProc[Pstream::myProcNo()][curProc][celli], pMin_), pMax_);

            scalar z2i = min(max(Z2Proc[Pstream::myProcNo()][curProc][celli], z2Min_), z2Max_);
            scalar c2i = min(max(C2Proc[Pstream::myProcNo()][curProc][celli], c2Min_), c2Max_);

            scalar Chii = min(max(ChiProc[Pstream::myProcNo()][curProc][celli], ChiMin_), ChiMax_);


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
                                curDt = min(timeLeft, max(1e-4*deltaT, dtStar));
                            }

                        }

                        pv0 = pv1;
                        pv1 = pv1 + cDot * curDt;

                        pv1Normalized = pv1;

                        timeLeft -= curDt;

                        nSteps++;

                    }

                    pvsProc[Pstream::myProcNo()][curProc][celli] = cDot;

                }

            }
            
            if(zi < fLibrary_->ZMinForLibrary())
            {
                pvsProc[Pstream::myProcNo()][curProc][celli] = 0.0;
            }
            if(zi > fLibrary_->ZMaxForLibrary())
            {
                pvsProc[Pstream::myProcNo()][curProc][celli] = 0.0;
            }
            if(Tui < fLibrary_->tMinForLibrary())
            {
                pvsProc[Pstream::myProcNo()][curProc][celli] = 0.0;
            }

        }

    }



    for(label curProc = 0; curProc < Pstream::nProcs(); curProc++)
    {
        if(curProc != Pstream::myProcNo())
        {
            OPstream zOut(Pstream::blocking, curProc);
            zOut << pvsProc[Pstream::myProcNo()][curProc];
        }
    }

    for(label curProc = 0; curProc < Pstream::nProcs(); curProc++)
    {
        if(curProc != Pstream::myProcNo())
        {
            IPstream fromzOut(Pstream::blocking, curProc);
            scalarField pvsFrom = (fromzOut);

            pvsProc[Pstream::myProcNo()][curProc] = pvsFrom;

        }
    }

    for(label curProc = 0; curProc < Pstream::nProcs(); curProc++)
    {
        forAll(cellLabelsInProcs[curProc], celli)
        {
            pvDot[cellLabelsInProcs[curProc][celli]] = pvsProc[Pstream::myProcNo()][curProc][celli];
        }
    }

    forAll(pvDot, celli)
    {
        pvDot[celli] = rho[celli]*pvDot[celli];
    }
        

    return pvDot;

}

Foam::volScalarField Foam::ADFParallelNOxLibrary::NOxMax
(
    const scalar& deltaT,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& Chi,
    const volScalarField& Tu,
    const volScalarField& p,
    volScalarField& Sh
) const
{

    volScalarField maxC
    (
        IOobject
        (
            "ADFParallelNOxLibrary::NOxMax",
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

    PtrList<scalarField> dataIntervals(nDimensions_);

    dataIntervals.set(0, NOxInterval_);
    dataIntervals.set(1, z2Interval_);
    dataIntervals.set(2, zInterval_);
    dataIntervals.set(3, ChiInterval_);
    dataIntervals.set(4, tInterval_);
    dataIntervals.set(5, pInterval_);

    PtrList<PtrList<scalarField> > ZProc(Pstream::nProcs());
    PtrList<PtrList<scalarField> > Z2Proc(Pstream::nProcs());
    PtrList<PtrList<scalarField> > CProc(Pstream::nProcs());
    PtrList<PtrList<scalarField> > C2Proc(Pstream::nProcs());
    PtrList<PtrList<scalarField> > ChiProc(Pstream::nProcs());
    PtrList<PtrList<scalarField> > TuProc(Pstream::nProcs());
    PtrList<PtrList<scalarField> > pProc(Pstream::nProcs());

    #include "distributeCells.H"

    PtrList<PtrList<scalarField> > maxCProc(Pstream::nProcs());
    
    forAll(maxCProc, masterProci)
    {
        maxCProc.set
        (
            masterProci,
            new PtrList<scalarField>(Pstream::nProcs())
        );

        forAll(maxCProc[masterProci], slaveProci)
        {
            maxCProc[masterProci].set
            (
                slaveProci,
                new scalarField(0)
            );
        }
       
    }

    forAll(Z, celli)
    {
        label masterIndex = Pstream::myProcNo();
        label curProcIndex = cellsToProc[celli];
        label curSize = maxCProc[masterIndex][curProcIndex].size();

        maxCProc[masterIndex][curProcIndex].setSize(curSize+1);
        maxCProc[masterIndex][curProcIndex][curSize] = maxC[celli];

    }

    for(label curProc = 0; curProc < Pstream::nProcs(); curProc++)
    {

        forAll(ZProc[Pstream::myProcNo()][curProc], celli)
        {

            scalar ci = min(max(CProc[Pstream::myProcNo()][curProc][celli], 0), 1);
            scalar zi = min(max(ZProc[Pstream::myProcNo()][curProc][celli], ZMin_), ZMax_);
            scalar Tui = TuProc[Pstream::myProcNo()][curProc][celli];
            scalar pi = min(max(pProc[Pstream::myProcNo()][curProc][celli], pMin_), pMax_);

            scalar z2i = min(max(Z2Proc[Pstream::myProcNo()][curProc][celli], z2Min_), z2Max_);
            scalar c2i = min(max(C2Proc[Pstream::myProcNo()][curProc][celli], c2Min_), c2Max_);

            scalar Chii = min(max(ChiProc[Pstream::myProcNo()][curProc][celli], ChiMin_), ChiMax_);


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
                tableData_[MaxNOx],
                dataIntervals,
                NOxInterval_
            );

            maxCProc[Pstream::myProcNo()][curProc][celli] = maxPV;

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
                maxCProc[Pstream::myProcNo()][curProc][celli] = 0.0;
            }

        }
    }

    for(label curProc = 0; curProc < Pstream::nProcs(); curProc++)
    {
        if(curProc != Pstream::myProcNo())
        {
            OPstream zOut(Pstream::blocking, curProc);
            zOut << maxCProc[Pstream::myProcNo()][curProc];
        }
    }

    for(label curProc = 0; curProc < Pstream::nProcs(); curProc++)
    {
        if(curProc != Pstream::myProcNo())
        {
            IPstream fromzOut(Pstream::blocking, curProc);
            scalarField maxCFrom = (fromzOut);

            maxCProc[Pstream::myProcNo()][curProc] = maxCFrom;

        }
    }

    for(label curProc = 0; curProc < Pstream::nProcs(); curProc++)
    {
        forAll(cellLabelsInProcs[curProc], celli)
        {
            maxC[cellLabelsInProcs[curProc][celli]] = maxCProc[Pstream::myProcNo()][curProc][celli];
        }
    }

    maxC.correctBoundaryConditions();

    return maxC;
}


Foam::scalar Foam::ADFParallelNOxLibrary::interpolateCDot
(
    label ic2Prev,
    label ic2Next,
    label iz2Prev,
    label iz2Next,
    label icPrev,
    label icNext,
    label izPrev,
    label izNext,
    label iChiPrev,
    label iChiNext,
    label itPrev,
    label itNext,
    label ipPrev,
    label ipNext,
    scalar p,
    scalar T,
    scalar Chi,
    scalar Z,
    scalar c,
    scalar Z2,
    scalar c2,
    const scalarIOList& dataField,
    const PtrList<scalarField>& dataIntervals,
    const scalarField& pvArray
) const
{

    scalarField queryPoint(nDimensions_, 0);


    queryPoint[pressure] = p;
    queryPoint[mixtureFraction] = Z;
    queryPoint[scalarDiss] = Chi;
    queryPoint[temperature] = T;
    queryPoint[progressVariable] = c;
    queryPoint[segMF] = Z2;

    #include "getDefinedNOxADFParallelIndexes.H"

    if(tableIndexesSize == 1)
    {
        // compute index and return exact point location
        label curIndexInTable = getTableFullIndex
        (
            ipPrev,
            itPrev,
            iChiPrev,
            izPrev,
            iz2Prev,
            icPrev,
            nTIntervals_,
            nChiIntervals_,
            nZIntervals_,
            nZ2Intervals_,
            pvArray.size()
        );
        return dataField[curIndexInTable];
    }

    #include "calcDefinedADFParallelNOxWeights.H"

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
            tableIndexes[i][scalarDiss],
            tableIndexes[i][mixtureFraction],
            tableIndexes[i][segMF],
            tableIndexes[i][progressVariable],
            nTIntervals_,
            nChiIntervals_,
            nZIntervals_,
            nZ2Intervals_,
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

Foam::scalar Foam::ADFParallelNOxLibrary::multiLinearInterpolation
(
    label ic2Prev,
    label ic2Next,
    label iz2Prev,
    label iz2Next,
    label icPrev,
    label icNext,
    label izPrev,
    label izNext,
    label iChiPrev,
    label iChiNext,
    label itPrev,
    label itNext,
    label ipPrev,
    label ipNext,
    scalar p,
    scalar T,
    scalar Chi,
    scalar Z,
    scalar c,
    scalar Z2,
    scalar c2,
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
    queryPoint[scalarDiss] = Chi;
    queryPoint[segMF] = Z2;

    #include "getDefinedNOxADFParallelIndexesPVSource.H"

    if(tableIndexesSize == 1)
    {
        // compute index and return exact point location
        label curIndexInTable = getTableFullIndex
        (
            ipPrev,
            itPrev,
            iChiPrev,
            izPrev,
            iz2Prev,
            icPrev,
            nTIntervals_,
            nChiIntervals_,
            nZIntervals_,
            nZ2Intervals_,
            pvArray.size()
        );
        return dataField[curIndexInTable];
    }

    #include "calcDefinedADFParallelNOxWeightsPVSource.H"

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
            tableIndexes[i][scalarDiss],
            tableIndexes[i][mixtureFraction],
            tableIndexes[i][segMF],
            tableIndexes[i][progressVariable],
            nTIntervals_,
            nChiIntervals_,
            nZIntervals_,
            nZ2Intervals_,
            pvArray.size()
        );

        valueAtDataIndex[i] = dataField[curIndexInTable];
    }

    scalar interpolatedValue = sum(weights*valueAtDataIndex)/totalVolume;

    return sum(weights*valueAtDataIndex)/totalVolume;


}

Foam::label Foam::ADFParallelNOxLibrary::getTableFullIndex
(
    label pIndex,
    label tIndex,
    label ChiIndex,
    label zIndex,
    label z2Index,
    label cIndex,
    label nTIntervals,
    label nChiIntervals,
    label nZIntervals,
    label nZ2Intervals,
    label nCIntervals
) const
{

    label fullI =   pIndex *   (nTIntervals) *  (nChiIntervals) * (nZIntervals) * (nZ2Intervals) *  (nCIntervals)  +
                    tIndex *   (nChiIntervals) * (nZIntervals) * (nZ2Intervals) *  (nCIntervals)  +
                    ChiIndex * (nZIntervals) * (nZ2Intervals) *  (nCIntervals)  +
                    zIndex *   (nCIntervals) *  (nZ2Intervals) +
                    z2Index *  (nCIntervals) +
                    cIndex ;

/*
    label fullI =   pIndex * (nTIntervals) * (nZIntervals) * (nCIntervals) * (nC2Intervals) * (nZ2Intervals)+
                    tIndex * (nZIntervals) * (nCIntervals) * (nC2Intervals) * (nZ2Intervals) +
                    zIndex * (nCIntervals) * (nC2Intervals) * (nZ2Intervals) +
                    cIndex * (nC2Intervals) * (nZ2Intervals) +
                    c2Index * (nZ2Intervals) +
                    z2Index;
*/
    return fullI;

}





