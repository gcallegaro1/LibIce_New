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

#include "ADFPDFflameletLibrary.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "IFstream.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

    defineTypeNameAndDebug(ADFPDFflameletLibrary, 0);

    addToRunTimeSelectionTable
    (
        flameletCombustionLibrary,
        ADFPDFflameletLibrary,
        dictionary
    );

}

const label ADFPDFflameletLibrary::nDimensions_(7);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::ADFPDFflameletLibrary::ADFPDFflameletLibrary
(
    dictionary dict, const Time& T
)
:
    flameletCombustionLibrary(dict, T),
    libraryDict_(dict),
    masterDir_(fileName(libraryDict_.lookup("masterDir")).expand()),
    tableName_(libraryDict_.lookup("tableName")),
    PSRlibraryPath_(fileName(masterDir_/tableName_)),

    ADFPDFTableName_(tableName_),

    ADFPDFTime_
    (
        Time::controlDictName,
        masterDir_,
        ADFPDFTableName_
    ),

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

    ChiMin_(min(ChiInterval_)),
    ChiMax_(max(ChiInterval_)),

    z2Min_(min(z2Interval_)),
    z2Max_(max(z2Interval_)),

    c2Min_(min(c2Interval_)),
    c2Max_(max(c2Interval_)),

    nSubCycles_(libraryDict_.lookupOrDefault("nSubCycles" , 1)),

    nZIntervals_(zInterval_.size()),
    nTIntervals_(tInterval_.size()),
    nPIntervals_(pInterval_.size()),
    nChiIntervals_(ChiInterval_.size()),
    nCIntervals_(cInterval_.size()),
    nZ2Intervals_(z2Interval_.size()),
    nC2Intervals_(c2Interval_.size()),

    stoichiometricMixtureFraction_(readScalar(settingsDict_.lookup("stoichiometricMixtureFraction"))),

    equivMaxForLibrary_(readScalar(libraryDict_.lookup("equivMaxForLibrary"))),
    equivMinForLibrary_(readScalar(libraryDict_.lookup("equivMinForLibrary"))),

    tableData_(2+outputSpecies_.size()+nVirtualSpecies),

    dataIntervals_(7),

    logTemperature_(libraryDict_.lookup("logTemperature")),
    logTime_(libraryDict_.lookup("logTime")),

    //lo aggiungo per evitare di calcolare il cDot con la c troppo piccola
    minCForCDot_(readScalar(libraryDict_.lookup("minCForCDot"))),

    pvSourceFromTime_(libraryDict_.lookup("pvSourceFromTime")),
    outputSpeciesW_(settingsDict_.lookup("outputSpeciesW")),

    ATOL_(settingsDict_.lookupOrDefault("ATOL", 1))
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

    label cMinIndex = 0;
    label cMaxIndex = 0;

    label curLabel = 0;

    tableData_.set
    (
        curLabel,
        new scalarIOList
        (
            IOobject
            (
                "segregatedcDot",
                ADFPDFTime_.constant(),
                ADFPDFTime_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );

    //Info << "segregatedCdot = " << tableData_[curLabel] << endl;

    curLabel++;

    tableData_.set
    (
        curLabel,
        new scalarIOList
        (
            IOobject
            (
                "segregatedtableSh",
                ADFPDFTime_.constant(),
                ADFPDFTime_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );

    curLabel++;

    scalar curEnd = curLabel + nVirtualSpecies;

    label localLabel = 0;

    for(label i = curLabel; i < curEnd; i++)
    {

        tableData_.set
        (
            i,
            new scalarIOList
            (
                IOobject
                (
                    "segregatedvirtualSpecies"+Foam::name(localLabel),
                    ADFPDFTime_.constant(),
                    ADFPDFTime_,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            )
        );

        localLabel++;

    }

    curLabel = curEnd;
    curEnd = curLabel + nOutputSpecies;

    localLabel = 0;

    for(label i = curLabel; i < curEnd; i++)
    {


        tableData_.set
        (
            i,
            new scalarIOList
            (
                IOobject
                (
                    "segregatedoutputSpecies"+outputSpecies_[localLabel],
                    ADFPDFTime_.constant(),
                    ADFPDFTime_,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            )
        );

        localLabel++;

    }

    label curTableSize = tableData_.size();

    tableData_.setSize(curTableSize+1);

    tableData_.set
    (
        curTableSize,
        new scalarIOList
        (
            IOobject
            (
                "segregatedpvTime",
                ADFPDFTime_.constant(),
                ADFPDFTime_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );

    curTableSize = tableData_.size();

    tableData_.setSize(curTableSize+1);

    cMaxIndex = curTableSize;

    tableData_.set
    (
        curTableSize,
        new scalarIOList
        (
            IOobject
            (
                "segregatedcMax",
                ADFPDFTime_.constant(),
                ADFPDFTime_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );


    curTableSize = tableData_.size();

    tableData_.setSize(curTableSize+1);

    cMinIndex = curTableSize;
    tableData_.set
    (
        curTableSize,
        new scalarIOList
        (
            IOobject
            (
                "segregatedcMin",
                ADFPDFTime_.constant(),
                ADFPDFTime_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );

    dataIntervals_.set(0, z2Interval_);
    dataIntervals_.set(1, c2Interval_);
    dataIntervals_.set(2, cInterval_);
    dataIntervals_.set(3, zInterval_);
    dataIntervals_.set(4, ChiInterval_);
    dataIntervals_.set(5, tInterval_);
    dataIntervals_.set(6, pInterval_);

    label tableSizeFromInterval = z2Interval_.size() * c2Interval_.size() * cInterval_.size() * zInterval_.size() * ChiInterval_.size() * tInterval_.size() * pInterval_.size();
    label tableSizeFromFields = tableData_[0].size();

    Info << "tableSizeFromInterval = " << tableSizeFromInterval << ", tableSizeFromFields = " << tableSizeFromFields << endl;
    if(tableSizeFromInterval != tableSizeFromFields)
    {
        FatalErrorIn("Size from table arrays: ") << tableSizeFromInterval << "not consistent with data fields: " << tableSizeFromFields << abort(FatalError);
    }

}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::ADFPDFflameletLibrary::~ADFPDFflameletLibrary()
{}

// * * * * * * * * * * * * * * Member functions * * * * * * * * * * * * * * //

void Foam::ADFPDFflameletLibrary::updateComposition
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

        scalar chii = min(max(Chi[celli], ChiMin_), ChiMax_);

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
        getClosestIndexes(iChiPrev, iChiNext, chii, ChiInterval_, ChiMin_, ChiMax_);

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
            chii,
            zi,
            ci,
            z2i,
            c2i,
            tableData_
        );

/*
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
            chii,
            zi,
            ci,
            z2i,
            c2i,
            tableData_
        );
*/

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

    List<volScalarField::Boundary*> bY(Y.size());
    forAll(bY, ns)
    {
        bY[ns] = &Y[ns].boundaryFieldRef();
    }

    List<volScalarField::Boundary*> bYoutput(Youtput.size());
    forAll(bYoutput, ns)
    {
        bYoutput[ns] = &Youtput[ns].boundaryFieldRef();
    }    
    
    forAll(Z.boundaryField(), patchi)
    {

        forAll(Z.boundaryField()[patchi], facei)
        {

            scalar ci = min(max(C.boundaryField()[patchi][facei], 0), 1);
            scalar zi = min(max(Z.boundaryField()[patchi][facei], ZMin_), ZMax_);
            scalar Tui = min(max(Tu.boundaryField()[patchi][facei], TMin_), TMax_);
            scalar pi = min(max(p.boundaryField()[patchi][facei], pMin_), pMax_);

            scalar z2i = min(max(Z2.boundaryField()[patchi][facei], z2Min_), z2Max_);
            scalar c2i = min(max(C2.boundaryField()[patchi][facei], c2Min_), c2Max_);

            scalar chii = min(max(Chi.boundaryField()[patchi][facei], ChiMin_), ChiMax_);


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
            getClosestIndexes(iChiPrev, iChiNext, chii, ChiInterval_, ChiMin_, ChiMax_);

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
                chii,
                zi,
                ci,
                z2i,
                c2i,
                tableData_
            );

 /*           forAll(Y, i)
            {
                Y[i].boundaryField()[patchi][facei] = 0.0;
            }

            Y[fuelIndexes_[0]].boundaryField()[patchi][facei] = interpData[2+virtualIndexing::fuel];
            Y[o2Index_].boundaryField()[patchi][facei] = interpData[2+virtualIndexing::O2];
            Y[n2Index_].boundaryField()[patchi][facei] = interpData[2+virtualIndexing::N2];
            Y[co2Index_].boundaryField()[patchi][facei] = interpData[2+virtualIndexing::CO2];
            Y[h2oIndex_].boundaryField()[patchi][facei] = interpData[2+virtualIndexing::H2O];
            Y[h2Index_].boundaryField()[patchi][facei] = interpData[2+virtualIndexing::H2];
            Y[coIndex_].boundaryField()[patchi][facei] = interpData[2+virtualIndexing::CO];

            forAll(Youtput, i)
            {
                Youtput[i].boundaryField()[patchi][facei] = interpData[2+nVirtualSpecies+i];
            }*/
            forAll(Y, i)
            {
                (*bY[i])[patchi][facei] = 0.0;
            }

            (*bY[fuelIndexes_[0]])[patchi][facei] = interpData[2+virtualIndexing::fuel];
            (*bY[o2Index_])[patchi][facei] = interpData[2+virtualIndexing::O2];
            (*bY[n2Index_])[patchi][facei] = interpData[2+virtualIndexing::N2];
            (*bY[co2Index_])[patchi][facei] = interpData[2+virtualIndexing::CO2];
            (*bY[h2oIndex_])[patchi][facei] = interpData[2+virtualIndexing::H2O];
            (*bY[h2Index_])[patchi][facei] = interpData[2+virtualIndexing::H2];
            (*bY[coIndex_])[patchi][facei] = interpData[2+virtualIndexing::CO];

            forAll(Youtput, i)
            {
                //Youtput[i].boundaryFieldRef()[patchi][facei] = interpData[2+nVirtualSpecies+i];
                (*bYoutput[i])[patchi][facei] = interpData[2+nVirtualSpecies+i];
            } 
        }
    }
}


Foam::volScalarField Foam::ADFPDFflameletLibrary::pv2Source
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


Foam::tmp<volScalarField> Foam::ADFPDFflameletLibrary::pvSource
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
    tmp<volScalarField> tpvDot
    (
        new volScalarField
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
        )
    );
    
    volScalarField& pvDot = tpvDot.ref();

    /*
    scalarIOList nonNormalizedCdot
    (
        IOobject
        (
            "tauDly",
            ADFPDFTime_.constant(),
            ADFPDFTime_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        tableData_[0] * (tableData_[tableData_.size() - 2] - tableData_[tableData_.size() - 1]) // modified
    );
    */

    //Info << "nonNormalizedCdot = " << nonNormalizedCdot << endl;

  /*  scalar maxPVS = -GREAT;
    scalar minPVS = GREAT;
    scalar cAtMaxPVS = 0;
    scalar ZATMaxPVS = 0;
    scalar TATMaxPVS = 0;

    scalar cAtMinPVS = 0;
    scalar ZATMinPVS = 0;
    scalar TATMinPVS = 0;*/

    forAll(Z, celli)
    {

        scalar ci = min(max(C[celli], 0), 1);
        scalar zi = min(max(Z[celli], ZMin_), ZMax_);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar pi = min(max(p[celli], pMin_), pMax_);

        scalar z2i = min(max(Z2[celli], z2Min_), z2Max_);
        scalar c2i = min(max(C2[celli], c2Min_), c2Max_);

        scalar chii = min(max(Chi[celli], ChiMin_), ChiMax_);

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
        getClosestIndexes(iChiPrev, iChiNext, chii, ChiInterval_, ChiMin_, ChiMax_);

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

        scalar pv1Normalized = pv1;
        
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
                chii,
                zi,
                ci,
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
                chii,
                zi,
                ci,
                z2i,
                c2i,
                tableData_[tableData_.size() - 2]
            );

            pv0 *= (cMax - cMin);
            pv00 *= (cMax - cMin);
            pv1 *= (cMax - cMin);

            scalar timeLeft = deltaT;
         //   scalar cSize = cInterval_.size();
           // scalar dPv1 = GREAT;

         //   scalar dtStep = deltaT/scalar(nSubCycles_);

         //   scalar preC1 = 0;
          //  scalar preC0 = 0;

            scalar curDt = deltaT;
            label nSteps = 0;
            
            
            scalar pv1Normalized = pv1;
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

                    // TL old implementation interpolating the non-normalized source term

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
                        chii,
                        zi,
                        cInterval_[icPrev],
                        z2i,
                        c2i,
                        tableData_[0] // modified
                    );

                    //Pout << "cDot = " << cDot << endl;


                    scalar c1 = cInterval_[min(cInterval_.size()-1, icPost)] * (cMax - cMin);
                    scalar c0 = cInterval_[icPrev]  * (cMax - cMin);

                    scalar pv1Star = pv0 + cDot * curDt;


                    if(pv1Star > c1)
                    {
                        scalar dtStar = (c1-pv0)/max(cDot, VSMALL);
                        curDt = min(timeLeft, min(ATOL_*deltaT, dtStar));
                    }
                    //curDt = dtStep;

                }

                pv0 = pv1;
                pv1 = pv1 + cDot * curDt;

                pv1Normalized = pv1/max(cMax-cMin, SMALL);
                pv1Normalized = max(min(pv1Normalized, 1.0), 0.0);


                timeLeft -= curDt;

                nSteps++;

            }

            pvDot[celli] = rho[celli]*(pv1 - pv00)/deltaT;

            /*
            bool outputPvDot = false;
            if(pvDot[celli] > SMALL)
            {
                outputPvDot = true;
                Pout << "pv1 = " << pv1 << ", pv00 = " << pv00 << ", deltaT = " << deltaT << ", Z = " << zi << ", T = " << Tui << endl;
            }
            */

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

     /*       if(pvDot[celli] < minPVS)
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
            }*/
                
            /*    
            if(outputPvDot)
            {
                Pout << "pvDot 2 = " << pvDot[celli] << endl;
            } 
            */      
    
        }

    }


    return tpvDot;
}


Foam::volScalarField Foam::ADFPDFflameletLibrary::dcdp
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

    return dcdp;
}

// member functions per il calcolo di cMax e c0 -----------------------

Foam::tmp<volScalarField> Foam::ADFPDFflameletLibrary::cMax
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

    tmp<volScalarField> tmaxC
    (
        new volScalarField
        (
            IOobject
            (
                "flameletCombustionLibrary::cMax",
                Z.time().timeName(),
                Z.time(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            Z.mesh(),
            dimensionedScalar("zero", dimless, 0.0),
            fixedValueFvPatchScalarField::typeName
    //        fixedValueFvPatchScalarField::typeName
        )
    );

    volScalarField& maxC = tmaxC.ref();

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

        scalar chii = min(max(Chi[celli], ChiMin_), ChiMax_);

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
        getClosestIndexes(iChiPrev, iChiNext, chii, ChiInterval_, ChiMin_, ChiMax_);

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
            chii,
            zi,
            pv0,
            z2i,
            c2i,
            tableData_[tableData_.size() - 2] // modified
        );

        maxC[celli] = maxPV;

        if(zi < ZMinForLibrary_)
        {
//            maxC[celli] = 0.0;
        }

    }

    maxC.correctBoundaryConditions();

    return tmaxC;

}


Foam::tmp<volScalarField> Foam::ADFPDFflameletLibrary::c0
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

    tmp<volScalarField> tinitC
    (
        new volScalarField
        (
            IOobject
            (
                "definedPSRflameletLibrary::initC",
                Z.time().timeName(),
                Z.time(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            Z.mesh(),
            dimensionedScalar("zero", dimless, 0.0),
            fixedValueFvPatchScalarField::typeName
    //        zeroGradientFvPatchScalarField::typeName
        )
    );

    volScalarField& initC = tinitC.ref();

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

        scalar chii = min(max(Chi[celli], ChiMin_), ChiMax_);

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
        getClosestIndexes(iChiPrev, iChiNext, chii, ChiInterval_, ChiMin_, ChiMax_);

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
            chii,
            zi,
            pv0,
            z2i,
            c2i,
            tableData_[tableData_.size() - 1] // modified
        );

        initC[celli] = minPV;

        if(zi < ZMinForLibrary_)
        {
//            initC[celli] = 0.0;
        }

    }

    initC.correctBoundaryConditions();

    return tinitC;

}


Foam::scalar Foam::ADFPDFflameletLibrary::interpolateCDot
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
    const scalarIOList& dataField
) const
{

//Info << "siamo nell'interpolatecDot" << endl;

    scalarField queryPoint(nDimensions_, 0);

    queryPoint[pressure] = p;
    queryPoint[mixtureFraction] = Z;
    queryPoint[temperature] = T;
    queryPoint[progressVariable] = c;
    queryPoint[segPV] = c2;
    queryPoint[segMF] = Z2;

    #include "getADFPDFIndexes.H"

    if(tableIndexesSize == 1)
    {
        // compute index and return exact point location
        label curIndexInTable = getTableFullIndex(ipPrev, itPrev, iChiPrev, izPrev, icPrev, ic2Prev, iz2Prev);
        return dataField[curIndexInTable];
    }

    #include "calcADFPDFWeights.H"
    scalarField weights(tableIndexes.size(), 1);
//    scalarField valueAtDataIndex(tableIndexes.size());
//    labelList valueIndexes(tableIndexes.size());
    scalar interpolatedValue = 0;

    forAll(weights, i)
    {
        forAll(activeCoord, j)
        {

            activeCoord[j]?
                weights[i] *= mag(queryPoint[j] - dataIntervals_[j][oppositeIndexes[i][j]])
                :
                weights[i] *= 1.0
            ;

        }

        interpolatedValue +=
                                weights[i]
                                *
                                dataField
                                [
                                    getTableFullIndex
                                    (
                                        tableIndexes[i][pressure],
                                        tableIndexes[i][temperature],
                                        tableIndexes[i][scalarDiss],
                                        tableIndexes[i][mixtureFraction],
                                        tableIndexes[i][progressVariable],
                                        tableIndexes[i][segPV],
                                        tableIndexes[i][segMF]
                                    )
                                ];


    }


    return interpolatedValue/totalVolume;

/*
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
            tableIndexes[i][mixtureFraction],
            tableIndexes[i][progressVariable],
            tableIndexes[i][segPV],
            tableIndexes[i][segMF]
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
*/


}

Foam::scalar Foam::ADFPDFflameletLibrary::multiLinearInterpolation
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
    const scalarIOList& dataField
) const
{

    scalarField queryPoint(nDimensions_, 0);

    queryPoint[pressure] = p;
    queryPoint[mixtureFraction] = Z;
    queryPoint[temperature] = T;
    queryPoint[progressVariable] = c;
    queryPoint[scalarDiss] = Chi;
    queryPoint[segPV] = c2;
    queryPoint[segMF] = Z2;

    #include "getADFPDFIndexesPVSource.H"

    if(tableIndexesSize == 1)
    {
        // compute index and return exact point location
        label curIndexInTable = getTableFullIndex(ipPrev, itPrev, iChiPrev, izPrev, icPrev, ic2Prev, iz2Prev);
        return dataField[curIndexInTable];
    }

    #include "calcADFPDFWeightsPVSource.H"

    scalarField weights(tableIndexes.size(), 1);

    scalar interpolatedValue = 0;

    forAll(weights, i)
    {
        forAll(activeCoord, j)
        {

            activeCoord[j]?
                weights[i] *= mag(queryPoint[j] - dataIntervals_[j][oppositeIndexes[i][j]])
                :
                weights[i] *= 1.0
            ;

        }

        interpolatedValue +=
                                weights[i]
                                *
                                dataField
                                [
                                    getTableFullIndex
                                    (
                                        tableIndexes[i][pressure],
                                        tableIndexes[i][temperature],
                                        tableIndexes[i][scalarDiss],
                                        tableIndexes[i][mixtureFraction],
                                        tableIndexes[i][progressVariable],
                                        tableIndexes[i][segPV],
                                        tableIndexes[i][segMF]
                                    )
                                ];
    }

    return interpolatedValue/totalVolume;

/*
    // original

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
            tableIndexes[i][mixtureFraction],
            tableIndexes[i][progressVariable],
            tableIndexes[i][segPV],
            tableIndexes[i][segMF]
        );

        valueAtDataIndex[i] = dataField[curIndexInTable];
    }

    scalar interpolatedValue = sum(weights*valueAtDataIndex)/totalVolume;

    return sum(weights*valueAtDataIndex)/totalVolume;
*/

}

Foam::scalarField Foam::ADFPDFflameletLibrary::multiLinearInterpolation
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
    const PtrList<scalarIOList>& dataFields
) const
{

//    Info << "multilinear" << endl;

    scalarField queryPoint(nDimensions_, 0);

    queryPoint[pressure] = p;
    queryPoint[mixtureFraction] = Z;
    queryPoint[temperature] = T;
    queryPoint[progressVariable] = c;
    queryPoint[scalarDiss] = Chi;
    queryPoint[segPV] = c2;
    queryPoint[segMF] = Z2;

    #include "getADFPDFIndexes.H"

    if(tableIndexesSize == 1)
    {
        // compute index and return exact point location
        label curIndexInTable = getTableFullIndex(ipPrev, itPrev, iChiPrev, izPrev, icPrev, ic2Prev, iz2Prev);

        scalarField interpolatedData(dataFields.size());
        forAll(interpolatedData, kk)
        {
            interpolatedData[kk] = dataFields[kk][curIndexInTable];
        }

        return interpolatedData;
    }

    #include "calcADFPDFWeights.H"

    scalarField weights(tableIndexes.size(), 1);


    //labelList valueIndexes(tableIndexes.size());
    scalarField interpolatedValues(dataFields.size(), 0.0);

/*
    PtrList<scalarField> valuesAtDataIndex(dataFields.size());

    forAll(valuesAtDataIndex, kk)
    {
        valuesAtDataIndex.set
        (
            kk,
            new scalarField(tableIndexes.size(), 0.0)
        );
    }
*/

    forAll(weights, i)
    {
        forAll(activeCoord, j)
        {

            activeCoord[j]?
            weights[i] *= mag(queryPoint[j] - dataIntervals_[j][oppositeIndexes[i][j]])
            :
            weights[i] *= 1.0
            ;

            /*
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
            */
        }

        label curTableIndex = getTableFullIndex
                                            (
                                                tableIndexes[i][pressure],
                                                tableIndexes[i][temperature],
                                                tableIndexes[i][scalarDiss],
                                                tableIndexes[i][mixtureFraction],
                                                tableIndexes[i][progressVariable],
                                                tableIndexes[i][segPV],
                                                tableIndexes[i][segMF]
                                            );

        forAll(interpolatedValues, ns)
        {
            interpolatedValues[ns] +=
                                        weights[i]
                                        *
                                        dataFields
                                        [ns]
                                        [curTableIndex];
        }

    }

    return interpolatedValues/totalVolume;

/*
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
            tableIndexes[i][mixtureFraction],
            tableIndexes[i][progressVariable],
            tableIndexes[i][segPV],
            tableIndexes[i][segMF]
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
*/

}

Foam::label Foam::ADFPDFflameletLibrary::getTableFullIndex
(
    label pIndex,
    label tIndex,
    label ChiIndex,
    label zIndex,
    label cIndex,
    label c2Index,
    label z2Index
) const
{

    label fullI =   pIndex * (nTIntervals_) * (nChiIntervals_) * (nZIntervals_) * (nCIntervals_) * (nC2Intervals_) * (nZ2Intervals_)+
                    tIndex * (nChiIntervals_) * (nZIntervals_) * (nCIntervals_) * (nC2Intervals_) * (nZ2Intervals_) +
                    ChiIndex * (nZIntervals_) * (nCIntervals_) * (nC2Intervals_) * (nZ2Intervals_) +
                    zIndex * (nCIntervals_) * (nC2Intervals_) * (nZ2Intervals_) +
                    cIndex * (nC2Intervals_) * (nZ2Intervals_) +
                    c2Index * (nZ2Intervals_) +
                    z2Index;

    return fullI;

}



Foam::volScalarField Foam::ADFPDFflameletLibrary::ignDly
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

Foam::volScalarField Foam::ADFPDFflameletLibrary::dlyFunc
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



