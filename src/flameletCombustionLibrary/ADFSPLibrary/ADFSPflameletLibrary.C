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

#include "ADFSPflameletLibrary.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "IFstream.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

    defineTypeNameAndDebug(ADFSPflameletLibrary, 0);

    addToRunTimeSelectionTable
    (
        flameletCombustionLibrary,
        ADFSPflameletLibrary,
        dictionary
    );

}

const label ADFSPflameletLibrary::nDimensions_(6);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::ADFSPflameletLibrary::ADFSPflameletLibrary
(
    dictionary dict, const Time& T
)
:
    flameletCombustionLibrary(dict, T),
    libraryDict_(dict),
    masterDir_(fileName(libraryDict_.lookup("masterDir")).expand()),
    tableName_(libraryDict_.lookup("ADFTableName")),
    PSRlibraryPath_(fileName(masterDir_/tableName_)),

    settingsFile_(PSRlibraryPath_/"tableProperties"),
    settingsDict_(settingsFile_),

    includeFuelEvaporation_(settingsDict_.lookup("includeFuelEvaporation")),
    assumeMixingLine_(settingsDict_.lookup("assumeMixingLine")),
    TFuelMixingLine_(settingsDict_.lookupOrDefault("TFuelMixingLine", 300)),
    rhoInPvSource_(settingsDict_.lookupOrDefault("rhoInPvSource", false)),

    outputSpecies_(settingsDict_.lookup("outputSpecies")),

    zInterval_(settingsDict_.lookup("zValues")),
    tInterval_(settingsDict_.lookup("tValues")),
    pInterval_(settingsDict_.lookup("pValues")),
    cInterval_(settingsDict_.lookup("cValues")),
    z2Interval_(settingsDict_.lookup("z2Values")),
    c2Interval_(settingsDict_.lookup("c2Values")),
    ChiInterval_(settingsDict_.lookup("ChiInterval")),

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

    ChiMin_(min(ChiInterval_)),
    ChiMax_(max(ChiInterval_)),

    nSubCycles_(libraryDict_.lookupOrDefault("nSubCycles" , 1)),

    nZIntervals_(zInterval_.size()),
    nTIntervals_(tInterval_.size()),
    nPIntervals_(pInterval_.size()),
    nCIntervals_(cInterval_.size()),
    nZ2Intervals_(z2Interval_.size()),
    nC2Intervals_(c2Interval_.size()),
    nChiIntervals_(ChiInterval_.size()),

    stoichiometricMixtureFraction_(readScalar(settingsDict_.lookup("stoichiometricMixtureFraction"))),

    equivMaxForLibrary_(readScalar(libraryDict_.lookup("equivMaxForLibrary"))),
    equivMinForLibrary_(readScalar(libraryDict_.lookup("equivMinForLibrary"))),

    tableData_(2+outputSpecies_.size()+nVirtualSpecies),

    dataIntervals_(6),

    logTemperature_(libraryDict_.lookup("logTemperature")),
    logTime_(libraryDict_.lookup("logTime")),

    //lo aggiungo per evitare di calcolare il cDot con la c troppo piccola
    minCForCDot_(readScalar(libraryDict_.lookup("minCForCDot"))),

    pvSourceFromTime_(libraryDict_.lookup("pvSourceFromTime")),
    outputSpeciesW_(settingsDict_.lookup("outputSpeciesW"))
{

    Info << "stoichiometricMixtureFraction is " << stoichiometricMixtureFraction_ << endl;

    if(rhoInPvSource_)
    {
        Info << "rhoInPvSource TRUE" << endl;
    }

    if(libraryDict_.found("tMinForLibrary"))
    {
        tMinForLibrary_ = readScalar(libraryDict_.lookup("tMinForLibrary"));
    }

    if(libraryDict_.found("tMaxForLibrary"))
    {
        tMaxForLibrary_ = readScalar(libraryDict_.lookup("tMaxForLibrary"));
    }

    ZMinForLibrary_ =  equivMinForLibrary_/(equivMinForLibrary_ - 1.0 + 1.0/stoichiometricMixtureFraction_);
    ZMaxForLibrary_ =  equivMaxForLibrary_/(equivMaxForLibrary_ - 1.0 + 1.0/stoichiometricMixtureFraction_);

    Info << "ZMaxForLibrary = " << ZMaxForLibrary_ << ", ZMinForLibrary = " << ZMinForLibrary_ << endl;

    label nOutputSpecies = outputSpecies_.size();

    label curLabel = 0;

    {
        IFstream cDotStream(PSRlibraryPath_/"ADFcDot");

        Info << "reading ADFcDot" << endl;
        tableData_.set
        (
            curLabel,
            new Field<floatScalar>(cDotStream)
    /*
            new scalarIOList
            (
                IOobject
                (
                    "ADFcDot",
                    PSRlibraryPath_,
                    Time_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                scalarField(cDotStream)
            )
    */
        );
    }

    curLabel++;

    {
        IFstream ShStream(PSRlibraryPath_/"ADFtableSh");

        tableData_.set
        (
            curLabel,
            new Field<floatScalar>(ShStream)
    /*
            new scalarIOList
            (
                IOobject
                (
                    "ADFtableSh",
                    PSRlibraryPath_,
                    Time_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                scalarField(0)
            )
    */
        );


    }

    curLabel++;

    scalar curEnd = curLabel + nVirtualSpecies;

    label localLabel = 0;

    for(label i = curLabel; i < curEnd; i++)
    {

        Info << "reading ADFvirtualSpecies" << Foam::name(localLabel) << endl;

        IFstream virtualSpeciesStream(PSRlibraryPath_/word("ADFvirtualSpecies"+Foam::name(localLabel)));

        tableData_.set
        (
            i,
            new Field<floatScalar>(virtualSpeciesStream)
            /*
            new scalarIOList
            (
                IOobject
                (
                    "ADFvirtualSpecies"+Foam::name(localLabel),
                    PSRlibraryPath_,
                    Time_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                scalarField(virtualSpeciesStream)
            )
            */
        );

        localLabel++;

    }

    curLabel = curEnd;
    curEnd = curLabel + nOutputSpecies;

    localLabel = 0;

    for(label i = curLabel; i < curEnd; i++)
    {

        Info << "reading ADFoutputSpecies" << outputSpecies_[localLabel] << endl;
        IFstream outputSpeciesStream(PSRlibraryPath_/word("ADFoutputSpecies"+outputSpecies_[localLabel]));
        tableData_.set
        (
            i,
            new Field<floatScalar>(outputSpeciesStream)
/*
            new scalarIOList
            (
                IOobject
                (
                    "ADFoutputSpecies"+outputSpecies_[localLabel],
                    PSRlibraryPath_,
                    Time_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                scalarField(outputSpeciesStream)
            )
*/
        );
        
        localLabel++;

    }

    label curTableSize = tableData_.size();

    tableData_.setSize(curTableSize+1);

    {
        IFstream pvTimeStream(PSRlibraryPath_/"ADFpvTime");

        tableData_.set
        (
            curTableSize,
            new Field<floatScalar>(pvTimeStream)
            /*
            new scalarIOList
            (
                IOobject
                (
                    "ADFpvTime",
                    PSRlibraryPath_,
                    Time_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                scalarField(0)
            )
            */
        );
    }

    curTableSize = tableData_.size();

    tableData_.setSize(curTableSize+1);

    Info << "reading ADFcMax" << endl;
    {
        IFstream cMaxStream(PSRlibraryPath_/"ADFcMax");

        tableData_.set
        (
            curTableSize,
            new Field<floatScalar>(cMaxStream)
            /*
            new scalarIOList
            (
                IOobject
                (
                    "ADFcMax",
                    PSRlibraryPath_,
                    Time_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                scalarField(cMaxStream)
            )
            */
        );

    }

    curTableSize = tableData_.size();

    tableData_.setSize(curTableSize+1);

    Info << "reading ADFcMin" << endl;
    {
        IFstream cMinStream(PSRlibraryPath_/"ADFcMin");

        tableData_.set
        (
            curTableSize,
            new Field<floatScalar>(cMinStream)
            /*
            new scalarIOList
            (
                IOobject
                (
                    "ADFcMin",
                    PSRlibraryPath_,
                    Time_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                scalarField(cMinStream)
            )
            */
        );

    }
    Info << "setting data intervals sizes" << endl;

//    dataIntervals_.set(0, c2Interval_);
    dataIntervals_.set(0, cInterval_);
    dataIntervals_.set(1, z2Interval_);
    dataIntervals_.set(2, zInterval_);
    dataIntervals_.set(3, ChiInterval_);
    dataIntervals_.set(4, tInterval_);
    dataIntervals_.set(5, pInterval_);

    label tableSizeFromInterval = z2Interval_.size() * c2Interval_.size() * cInterval_.size() * zInterval_.size() * tInterval_.size() * pInterval_.size() * ChiInterval_.size();

    label tableSizeFromFields = tableData_[0].size();

    Info << "tableSizeFromInterval = " << tableSizeFromInterval << ", tableSizeFromFields = " << tableSizeFromFields << endl;

    maxTableData_.setSize(tableData_.size());
    minTableData_.setSize(tableData_.size());
    

    forAll(tableData_, i)
    {
        Info << "table " << i << ", size = " << tableData_[i].size() << endl;
//        Info << "name " << tableData_[i].name() << ", max = " << max(tableData_[i]) << ", min = " << min(tableData_[i]) << endl;
        maxTableData_[i] = max(tableData_[i]);
        minTableData_[i] = min(tableData_[i]);

    }

    if(tableSizeFromInterval != tableSizeFromFields)
    {
        FatalErrorIn("Size from table arrays: ") << tableSizeFromInterval << "not consistent with data fields: " << tableSizeFromFields << abort(FatalError);
    }
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::ADFSPflameletLibrary::~ADFSPflameletLibrary()
{}

// * * * * * * * * * * * * * * Member functions * * * * * * * * * * * * * * //

void Foam::ADFSPflameletLibrary::updateComposition
(
    PtrList<volScalarField>& Y,
    PtrList<volScalarField>& Youtput,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& Chi,
    const volScalarField& Tu,
    const volScalarField& p
) const
{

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
        getClosestIndexes(icPrev, icNext, ci, cInterval_, 0, 1);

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
            ci,
            z2i,
            c2i,
            tableData_
        );

        forAll(Y, i)
        {
            Y[i][celli] = 0.0;
        }

        Y[fuelIndexes_[0]][celli] = interpData[2+virtualIndexing::fuel];
        Y[o2Index_][celli] = interpData[2+virtualIndexing::O2];
        Y[n2Index_][celli] = interpData[2+virtualIndexing::N2];
        Y[co2Index_][celli] = interpData[2+virtualIndexing::CO2];
        Y[h2oIndex_][celli] = interpData[2+virtualIndexing::H2O];
        Y[h2Index_][celli] = interpData[2+virtualIndexing::H2];
        Y[coIndex_][celli] = interpData[2+virtualIndexing::CO];

        forAll(Youtput, i)
        {
            Youtput[i][celli] = interpData[2+nVirtualSpecies+i];
        }
    }

}

Foam::volScalarField Foam::ADFSPflameletLibrary::pv2Source
(
    const scalar& deltaT,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& Chi,
    const volScalarField& Tu,
    const volScalarField& p,
    const volScalarField& cDot,
    volScalarField& Sh
) const
{
    volScalarField pv2Dot
    (
        IOobject
        (
            "pv2s",
            Z.time().timeName(),
            Z.time(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("zero", dimless/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );


    return pv2Dot;
}


Foam::volScalarField Foam::ADFSPflameletLibrary::pvSource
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
            "pvs",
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

            pv0 *= (cMax - cMin);
            pv0 += cMin;

            pv00 *= (cMax - cMin);
            pv00 += cMin;

            pv1 *= (cMax - cMin);
            pv1 += cMin;

            scalar timeLeft = deltaT;
            scalar cSize = cInterval_.size();
            scalar dPv1 = GREAT;

            scalar dtStep = deltaT/scalar(nSubCycles_);

            scalar preC1 = 0;
            scalar preC0 = 0;

            scalar curDt = deltaT;
            label nSteps = 0;

            scalar pv1Normalized = pv1;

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

                    //Pout << "zi = " << zi << ", cDot = " << cDot << ", Tui = " << Tui << ", z2i = " << z2i << endl;

                    scalar c1 = cInterval_[min(cInterval_.size()-1, icPost)];
                    scalar c0 = cInterval_[icPrev];

                    preC1 = c1;
                    preC0 = c0;

                    c1 *= (cMax - cMin);
                    c1 += cMin;

                    c0 *= (cMax - cMin);
                    c0 += cMin;

                    scalar pv1Star = pv0 + cDot * curDt;
                    if(pv1Star > c1)
                    {
                        scalar dtStar = (c1-pv0)/max(cDot, SMALL);
                        curDt = min(timeLeft, max(1e-2*deltaT, dtStar));
                    }

                }

                pv0 = pv1;
                pv1 = pv1 + cDot * curDt;

                pv1Normalized = (pv1-cMin)/max(VSMALL, cMax - cMin);
                timeLeft -= curDt;

                nSteps++;

            }

/*
            if(nSteps >= 2)
            {
                Pout << "pv source computed in " << nSteps << " steps"
                ", pv1 = " << (pv1-cMin)/(max(VSMALL, cMax - cMin)) <<
                ", pv0 = " << (pv00-cMin)/(max(VSMALL, cMax - cMin)) << ", zi = " << zi << endl;
            }
*/
            pvDot[celli] = rho[celli]*(pv1 - pv00)*(cMax - cMin)/deltaT;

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


    return pvDot;
}


Foam::volScalarField Foam::ADFSPflameletLibrary::dcdp
(
    const scalar& deltaT,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& Chi,
    const volScalarField& Tu,
    const volScalarField& p,
    volScalarField& Sh,
    const volScalarField& pvS
) const
{
    volScalarField dcdp
    (
        IOobject
        (
            "dcdp",
            Z.time().timeName(),
            Z.time(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("zero", dimless/p.dimensions(), 0.0),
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

    forAll(Z, celli)
    {
        scalar ci = min(max(C[celli], 0), 1);  // se calcolo cMax e cMin, altrimenti , cMin_), cMax_);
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

        // multi-linear interpolation

        scalar pv0 = ci;
        scalar pv00 = ci;
        scalar pv1 = ci;

        getClosestIndexes(icPrev, icNext, pv0, cInterval_, 0, 1);

        scalar dp = 1e5;
        scalar p0 = p[celli] - dp;
        scalar p1 = p[celli] + dp;

        scalar t0 = interpolateCDot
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
            p0,
            Tui,
            Chii,
            zi,
            pv0,
            z2i,
            c2i,
            tableData_[tableData_.size()-3] // modified
        );

        scalar t1 = interpolateCDot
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
            p0,
            Tui,
            Chii,
            zi,
            pv0,
            z2i,
            c2i,
            tableData_[tableData_.size()-3] // modified
        );


        scalar dtdp = (t0 - t1)/(p0 - p1);

        dcdp[celli] = dtdp*pvS[celli];
    }

    return dcdp;
}

// member functions per il calcolo di cMax e c0 -----------------------

Foam::volScalarField Foam::ADFSPflameletLibrary::cMax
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
            "cMax",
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

    forAll(Z, celli)
    {

        scalar ci = min(max(C[celli], 0), 1);  // se calcolo cMax e cMin, altrimenti , cMin_), cMax_);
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
        // multi-linear interpolation

        scalar pv0 = ci;
        scalar pv1 = ci;

        scalar timeLeft = deltaT;
        scalar cSize = cInterval_.size();
        scalar dPv1 = GREAT;

        getClosestIndexes(icPrev, icNext, max(pv1, minCForCDot_), cInterval_, 0, 1);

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
            tableData_[tableData_.size() - 2] // modified
        );

        maxC[celli] = maxPV;

        if(maxPV > maxTableData_[tableData_.size() - 2])
        {
            Pout << "maxPV = " << maxPV << ", maxTableData[tableData_.size() - 2] = " <<  maxTableData_[tableData_.size() - 2]
            << "pi = " << pi << ", Tui = " << Tui << ", zi = " << zi << ", pv0 = " << pv0
            << endl;
        }

        if(zi < ZMinForLibrary_)
        {
//            maxC[celli] = 0.0;
        }

    }

    maxC.correctBoundaryConditions();

    return maxC;
}


Foam::volScalarField Foam::ADFSPflameletLibrary::c0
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
    volScalarField initC
    (
        IOobject
        (
            "initC",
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

    forAll(Z, celli)
    {

        scalar ci = min(max(C[celli], 0), 1);  // se calcolo cMax e cMin, altrimenti , cMin_), cMax_);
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

        // multi-linear interpolation

        scalar pv0 = ci;
        scalar pv1 = ci;

        scalar timeLeft = deltaT;
        scalar cSize = cInterval_.size();
        scalar dPv1 = GREAT;

        getClosestIndexes(icPrev, icNext, max(pv1, minCForCDot_), cInterval_, 0, 1);

        label icPost = icNext;

        if(icNext == icPrev)
        {
            icPost = icPrev+1;
        }

        scalar minPV = 0;

        minPV = multiLinearInterpolation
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
            tableData_[tableData_.size() - 1] // modified
        );

        if(minPV > maxTableData_[tableData_.size() - 1])
        {
            Pout << "minPV = " << minPV << ", maxTableData[tableData_.size() - 1] = " <<  maxTableData_[tableData_.size() - 1]
            << "pi = " << pi << ", Tui = " << Tui << ", zi = " << zi << ", pv0 = " << pv0
            << endl;
        }

        initC[celli] = minPV;

        if(zi < ZMinForLibrary_)
        {
//            initC[celli] = 0.0;
        }

    }

    initC.correctBoundaryConditions();

    return initC;
}

//-----------------------------------------------------------------------------


Foam::label Foam::ADFSPflameletLibrary::binarySearch
(
    const scalarField& vec, label start, label end, const scalar& key
) const
{

    label middle = start + ((end - start) / 2);

    if(vec[middle] == key)
    {
        return middle;
    }
    else if(vec[middle] > key)
    {
        return binarySearch(vec, start, middle - 1, key);
    }

    return binarySearch(vec, middle + 1, end, key);
}

// nuovo getClosestIndexes -------------------------------------------------------------

void Foam::ADFSPflameletLibrary::getClosestIndexes
(
    label& iPrev,
    label& iNext,
    scalar x,
    const scalarField& vX,
    scalar vMin,
    scalar vMax
) const
{

    if(x <= vMin)
    {
        iPrev = 0;
        iNext = 0;
        return;
    }

    if(x >= vMax)
    {
        iPrev = vX.size()-1;
        iNext = vX.size()-1;
        return;
    }

    label lastLabel = -1;
    label closestLabel = vX.size()/2;
    label back = 0;
    label front = vX.size();

    do
    {
        if(x > vX[closestLabel])
        {
            back = closestLabel;
            lastLabel = closestLabel;
            closestLabel = 0.5 * (back + front);
        }
        else
        {
            front = closestLabel;
            lastLabel = closestLabel;
            closestLabel = 0.5 * (back + front);
        }
    }while(closestLabel != lastLabel);


    label iClosest = closestLabel;


    if
    (
        mag(vX[iClosest] - x) < VSMALL
    )
    {
//        Info << "getClosestIndexes::1, vX[iCurr] = " << vX[iClosest] << ", x = " << x << endl;
        iPrev = iClosest;
        iNext = iClosest;
        return;
    }

    if
    (
        vX[iClosest] < x
        &&
        vX[min(iClosest+1, vX.size()-1)] >= x
    )
    {
//        Info << "getClosestIndexes::2, vX[iCurr] = " << vX[iClosest] << ", vX[min(iCurr+1, vX.size()-1)] = " << vX[min(iClosest+1, vX.size()-1)] << endl;
        iPrev = iClosest;
        iNext = min(iClosest+1, vX.size()-1);
        return;
    }

    if
    (
        vX[iClosest] > x
        &&
        vX[max(iClosest-1, 0)] < x
    )
    {
//        Info << "getClosestIndexes::3, vX[iCurr] = " << vX[iClosest] << ", vX[max(iCurr-1, 0)] = " << vX[max(iClosest-1, 0)] << endl;
        iNext = iClosest;
        iPrev = max(iClosest-1, 0);
        return;
    }

    FatalErrorIn("Cannot handle table data, entry value: x = ")
                << x << ", min = " << vMin << ", max = " << vMax << abort(FatalError);

}

Foam::scalar Foam::ADFSPflameletLibrary::interpolateCDot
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
    const Field<floatScalar>& dataField
) const
{

//Info << "siamo nell'interpolatecDot" << endl;

    scalarField queryPoint(nDimensions_, 0);

    queryPoint[pressure] = p;
    queryPoint[mixtureFraction] = Z;
    queryPoint[temperature] = T;
    queryPoint[scalarDiss] = Chi;
    queryPoint[progressVariable] = c;
//    queryPoint[segPV] = c2;
    queryPoint[segMF] = Z2;

    #include "getADFSPIndexes.H"

    if(tableIndexesSize == 1)
    {
        // compute index and return exact point location
        label curIndexInTable = getTableFullIndex(ipPrev, itPrev, iChiPrev, izPrev, iz2Prev, icPrev);
        return dataField[curIndexInTable];
    }

    #include "calcADFSPWeights.H"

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
                    weights[i] *= mag(log(queryPoint[j]) - log(dataIntervals_[j][oppositeIndexes[i][j]]));
                }
                else
                {
                    weights[i] *= mag(queryPoint[j] - dataIntervals_[j][oppositeIndexes[i][j]]);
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
            tableIndexes[i][progressVariable]
//            tableIndexes[i][segPV]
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

Foam::scalar Foam::ADFSPflameletLibrary::multiLinearInterpolation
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
    const Field<floatScalar>& dataField
) const
{

    scalarField queryPoint(nDimensions_, 0);

    queryPoint[pressure] = p;
    queryPoint[mixtureFraction] = Z;
    queryPoint[temperature] = T;
    queryPoint[progressVariable] = c;
    queryPoint[scalarDiss] = Chi;
//    queryPoint[segPV] = c2;
    queryPoint[segMF] = Z2;

    // Pout << "for c:pre indexes" << endl;
    #include "getADFSPIndexesPVSource.H"
    // Pout << "for c:post indexes" << endl;

    if(tableIndexesSize == 1)
    {
        // compute index and return exact point location
        // Pout << "for c:pre tableIndexesSize" << endl;
        label curIndexInTable = getTableFullIndex(ipPrev, itPrev, iChiPrev, izPrev, iz2Prev, icPrev);
        // Pout << "for c:post tableIndexesSize" << endl;
        return dataField[curIndexInTable];
    }

    // Pout << "for c:pre calcADFWeightsPVSource" << endl;
    #include "calcADFSPWeightsPVSource.H"
    // Pout << "for c:pre calcADFWeightsPVSource" << endl;

    scalarField weights(tableIndexes.size(), 1);
    scalarField valueAtDataIndex(tableIndexes.size());

    // Pout << "for c:pre weights" << endl;

    label nActiveCoords3 = 0;

    forAll(weights, i)
    {
        forAll(activeCoord, j)
        {
            if(activeCoord[j])
            {
                if(j == temperature && logTemperature_)
                {
                    weights[i] *= mag(log(queryPoint[j]) - log(dataIntervals_[j][oppositeIndexes[i][j]]));
                }
                else
                {
                    weights[i] *= mag(queryPoint[j] - dataIntervals_[j][oppositeIndexes[i][j]]);
                }
                nActiveCoords3++;
            }
        }

        label curIndexInTable = getTableFullIndex
        (
            tableIndexes[i][pressure],
            tableIndexes[i][temperature],
            tableIndexes[i][scalarDiss],
            tableIndexes[i][mixtureFraction],
            tableIndexes[i][segMF],
            tableIndexes[i][progressVariable]
//            tableIndexes[i][segPV]
        );

        valueAtDataIndex[i] = dataField[curIndexInTable];
    }
    // Pout << "for c:post weights" << endl;

    scalar interpolatedValue = sum(weights*valueAtDataIndex)/totalVolume;

    return sum(weights*valueAtDataIndex)/totalVolume;

}

Foam::scalarField Foam::ADFSPflameletLibrary::multiLinearInterpolation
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
    const PtrList<Field<floatScalar> >& dataFields
) const
{

    scalarField queryPoint(nDimensions_, 0);

    queryPoint[pressure] = p;
    queryPoint[mixtureFraction] = Z;
    queryPoint[temperature] = T;
    queryPoint[scalarDiss] = Chi;
    queryPoint[progressVariable] = c;
    queryPoint[segMF] = Z2;
    
    #include "getADFIndexes.H"
    
    if(tableIndexesSize == 1)
    {
        // compute index and return exact point location

        label curIndexInTable = getTableFullIndex(ipPrev, itPrev, iChiPrev, izPrev, iz2Prev, icPrev);
        scalarField interpolatedData(dataFields.size());
        forAll(interpolatedData, kk)
        {
            interpolatedData[kk] = dataFields[kk][curIndexInTable];
        }

        return interpolatedData;
    }

    #include "calcADFWeights.H"

    scalarField weights(tableIndexes.size(), 1);

    PtrList<scalarField> valuesAtDataIndex(dataFields.size());

    forAll(valuesAtDataIndex, kk)
    {
        valuesAtDataIndex.set
        (
            kk,
            new scalarField(tableIndexes.size(), 0.0)
        );
    }

    forAll(weights, i)
    {
        forAll(activeCoord, j)
        {
            if(activeCoord[j])
            {
                if(j == temperature && logTemperature_)
                {
                    weights[i] *= mag(log(queryPoint[j]) - log(dataIntervals_[j][oppositeIndexes[i][j]]));
                }
                else
                {
                    weights[i] *= mag(queryPoint[j] - dataIntervals_[j][oppositeIndexes[i][j]]);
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
            tableIndexes[i][progressVariable]
        );

        forAll(valuesAtDataIndex, kk)
        {            
            valuesAtDataIndex[kk][i] = dataFields[kk][curIndexInTable];
        }

    }

    scalarField interpolatedValues(dataFields.size(), 0.0);
    forAll(interpolatedValues, i)
    {
        forAll(weights, kk)
        {
            interpolatedValues[i] += weights[kk]*valuesAtDataIndex[i][kk]/totalVolume;
        }
    }

    return interpolatedValues;

}

Foam::label Foam::ADFSPflameletLibrary::getTableFullIndex
(
    label pIndex,
    label tIndex,
    label chiIndex,
    label zIndex,
    label z2Index,
    label cIndex
//    label c2Index
) const
{

    label fullI =   pIndex *   (nTIntervals_) *  (nChiIntervals_) * (nZIntervals_) * (nZ2Intervals_) *  (nCIntervals_)  +
                    tIndex *   (nChiIntervals_) * (nZIntervals_) * (nZ2Intervals_) *  (nCIntervals_)  +
                    chiIndex * (nZIntervals_) * (nZ2Intervals_) *  (nCIntervals_)  +
                    zIndex *   (nCIntervals_) *  (nZ2Intervals_) +
                    z2Index *  (nCIntervals_) +
                    cIndex ;

    return fullI;

}



Foam::volScalarField Foam::ADFSPflameletLibrary::ignDly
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

    volScalarField tauID
    (
        IOobject
        (
            "tauID",
            Z.time().timeName(),
            Z.time(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("GREAT", dimTime, GREAT),
        zeroGradientFvPatchScalarField::typeName
    );

    return tauID;
}

Foam::volScalarField Foam::ADFSPflameletLibrary::dlyFunc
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

    scalarField Zdebug(0);
    scalarField cDebug(0);

    volScalarField IFuncDly
    (
        IOobject
        (
            "IFuncDly",
            Z.time().timeName(),
            Z.time(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("0", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    return IFuncDly;
}



