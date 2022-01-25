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

#include "definedPSRflameletLibrary.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "IFstream.H"
#include "SortableList.H"
#include <algorithm>
#include <vector>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

    defineTypeNameAndDebug(definedPSRflameletLibrary, 0);

    addToRunTimeSelectionTable
    (
        flameletCombustionLibrary,
        definedPSRflameletLibrary,
        dictionary
    );

}

const label definedPSRflameletLibrary::nDimensions_(4);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::definedPSRflameletLibrary::definedPSRflameletLibrary
(
    dictionary dict, const Time& T
)
:
    flameletCombustionLibrary(dict, T),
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
    includeFuelEvaporation_(settingsDict_.lookup("includeFuelEvaporation")),
    assumeMixingLine_(settingsDict_.lookup("assumeMixingLine")),
    TFuelMixingLine_(settingsDict_.lookupOrDefault("TFuelMixingLine", 300)),

    rhoInPvSource_(settingsDict_.lookupOrDefault("rhoInPvSource", false)),

    outputSpecies_(settingsDict_.lookup("outputSpecies")),

    zInterval_(settingsDict_.lookup("zValues")),
    tInterval_(settingsDict_.lookup("tValues")),
    pInterval_(settingsDict_.lookup("pValues")),

    ZMin_(min(zInterval_)),
    ZMax_(max(zInterval_)),
    TMin_(min(tInterval_)),
    TMax_(max(tInterval_)),
    pMin_(min(pInterval_)),
    pMax_(max(pInterval_)),

    nSubCycles_(libraryDict_.lookupOrDefault("nSubCycles" , 1)),

    cInterval_(settingsDict_.lookup("cValues")),
    c2Interval_(0),
    z2Interval_(0),
    ChiInterval_(0),

    nZIntervals_(zInterval_.size()),
    nTIntervals_(tInterval_.size()),
    nPIntervals_(pInterval_.size()),
    cSize_(cInterval_.size()),

    stoichiometricMixtureFraction_(readScalar(settingsDict_.lookup("stoichiometricMixtureFraction"))),

    equivMaxForLibrary_(readScalar(libraryDict_.lookup("equivMaxForLibrary"))),
    equivMinForLibrary_(readScalar(libraryDict_.lookup("equivMinForLibrary"))),

    tableData_(0),

    dataIntervals_(4),

    logTime_(libraryDict_.lookup("logTime")),
    logTemperature_(libraryDict_.lookup("logTemperature")),
    minCForCDot_(readScalar(libraryDict_.lookup("minCForCDot"))),
    pvSourceFromTime_(libraryDict_.lookup("pvSourceFromTime")),
    useNormalizedC_(false),

    limitIgnitionRange_(false),
    limitPVSourceWithDelay_(false),

    minZIgnitionRange_(ZMinForLibrary_),
    maxZIgnitionRange_(ZMaxForLibrary_),
    minCOutOfIgnitionRange_(0.0),

    outputSpeciesW_(settingsDict_.lookup("outputSpeciesW")),

    ATOL_(readScalar(libraryDict_.lookup("ATOL")))

{

    if(libraryDict_.found("useNormalizedC"))
    {
        useNormalizedC_ = Switch(libraryDict_.lookup("useNormalizedC"));
    }

    if(libraryDict_.found("tMinForLibrary"))
    {
        tMinForLibrary_ = readScalar(libraryDict_.lookup("tMinForLibrary"));
    }

    if(libraryDict_.found("tMaxForLibrary"))
    {
        tMaxForLibrary_ = readScalar(libraryDict_.lookup("tMaxForLibrary"));
    }

/*
    if(libraryDict_.found("ZMinForLibrary"))
    {
        ZMinForLibrary_ = readScalar(libraryDict_.lookup("ZMinForLibrary"));
    }

    if(libraryDict_.found("ZMaxForLibrary"))
    {
        ZMaxForLibrary_ = readScalar(libraryDict_.lookup("ZMaxForLibrary"));
    }
*/
    ZMinForLibrary_ =  equivMinForLibrary_/(equivMinForLibrary_ - 1.0 + 1.0/stoichiometricMixtureFraction_);
    ZMaxForLibrary_ =  equivMaxForLibrary_/(equivMaxForLibrary_ - 1.0 + 1.0/stoichiometricMixtureFraction_);

    Info << "ZMaxForLibrary = " << ZMaxForLibrary_ << ", ZMinForLibrary = " << ZMinForLibrary_ << endl;

    if(libraryDict_.found("tabulateEnthalpy"))
    {
        tabulateEnthalpy_ = Switch(libraryDict_.lookup("tabulateEnthalpy"));
    }

    if(libraryDict_.found("limitIgnitionRange"))
    {
        limitIgnitionRange_ = Switch(libraryDict_.lookup("limitIgnitionRange"));
    }

    if(libraryDict_.found("minZIgnitionRange"))
    {
        minZIgnitionRange_ = readScalar(libraryDict_.lookup("minZIgnitionRange"));
    }
    if(libraryDict_.found("limitPVSourceWithDelay"))
    {
        limitPVSourceWithDelay_ = Switch(libraryDict_.lookup("limitPVSourceWithDelay"));
    }


    if(libraryDict_.found("maxZIgnitionRange"))
    {
        maxZIgnitionRange_ = readScalar(libraryDict_.lookup("maxZIgnitionRange"));
    }

    if(libraryDict_.found("minCOutOfIgnitionRange"))
    {
        minCOutOfIgnitionRange_ = readScalar(libraryDict_.lookup("minCOutOfIgnitionRange"));
    }

    Info << "ZMinForLibrary is " << ZMinForLibrary_ << endl;



    label nOutputSpecies = outputSpecies_.size();

    label curLabel = 0;

    label curSize = tableData_.size();
    tableData_.setSize(curSize+1);

    tableData_.set
    (
        curSize,
        new scalarIOList
        (
            IOobject
            (
                "cDot",
                PSRTime_.constant(),
                PSRTime_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );

    curLabel++;

    curSize = tableData_.size();
    tableData_.setSize(curSize+1);

    tableData_.set
    (
        curSize,
        new scalarIOList
        (
            IOobject
            (
                "tableSh",
                PSRTime_.constant(),
                PSRTime_,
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

        curSize = tableData_.size();
        tableData_.setSize(curSize+1);

        tableData_.set
        (
            curSize,
            new scalarIOList
            (
                IOobject
                (
                    "virtualSpecies"+Foam::name(localLabel),
                    PSRTime_.constant(),
                    PSRTime_,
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

        curSize = tableData_.size();
        tableData_.setSize(curSize+1);

        tableData_.set
        (
            curSize,
            new scalarIOList
            (
                IOobject
                (
                    "outputSpecies"+outputSpecies_[localLabel],
                    PSRTime_.constant(),
                    PSRTime_,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            )
        );

        localLabel++;

    }

    curSize = tableData_.size();
    tableData_.setSize(curSize+1);


    tableData_.set
    (
        curSize,
        new scalarIOList
        (
            IOobject
            (
                "pvTime",
                PSRTime_.constant(),
                PSRTime_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );


    curSize = tableData_.size();
    tableData_.setSize(curSize+1);

    tableData_.set
    (
        curSize,
        new scalarIOList
        (
            IOobject
            (
                "tauDly",
                PSRTime_.constant(),
                PSRTime_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );


    curLabel++;

    curSize = tableData_.size();
    tableData_.setSize(curSize+1);

    tableData_.set
    (
        curSize,
        new scalarIOList
        (
            IOobject
            (
                "ITau",
                PSRTime_.constant(),
                PSRTime_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );

    curLabel++;


    curSize = tableData_.size();
    tableData_.setSize(curSize+1);

    tableData_.set
    (
        curSize,
        new scalarIOList
        (
            IOobject
            (
                "cMax",
                PSRTime_.constant(),
                PSRTime_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );


    curSize = tableData_.size();
    tableData_.setSize(curSize+1);

    tableData_.set
    (
        curSize,
        new scalarIOList
        (
            IOobject
            (
                "cMin",
                PSRTime_.constant(),
                PSRTime_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        )
    );

    dataIntervals_.set(0, cInterval_);
    dataIntervals_.set(1, zInterval_);
    dataIntervals_.set(2, tInterval_);
    dataIntervals_.set(3, pInterval_);

    Info << "TABLE DATA SIZE = " << tableData_.size() << endl;


}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::definedPSRflameletLibrary::~definedPSRflameletLibrary()
{}

// * * * * * * * * * * * * * * Member functions * * * * * * * * * * * * * * //

void Foam::definedPSRflameletLibrary::updateComposition
(
    PtrList<volScalarField>& Y,
    PtrList<volScalarField>& Youtput,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& ChiSt,
    const volScalarField& Tu,
    const volScalarField& p
) const
{

    forAll(Z, celli)
    {

        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi = min(max(Z[celli], ZMin_), ZMax_);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar pi = min(max(p[celli], pMin_), pMax_);

        label ipPrev, ipNext;
        getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

        label icPrev, icNext;
        getClosestIndexes(icPrev, icNext, ci, cInterval_, 0, 1);

        label izPrev, izNext;
        getClosestIndexes(izPrev, izNext, zi, zInterval_, ZMin_, ZMax_);

        label ituPrev, ituNext;
        getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);

        scalarField interpData = multiLinearInterpolation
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
            ci,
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

 /*   List<volScalarField::Boundary*> bY(Y.size());
    List<volScalarField::Boundary*> bYoutput(Youtput.size());
    
    forAll(bY, ns)
    {
        bY.append(&Y[ns].boundaryFieldRef());
    }

    forAll(bYoutput, ns)
    {
        bYoutput.append(&Youtput[ns].boundaryFieldRef());
    }*/
    //PtrList<volScalarField::Boundary> bY(Y.size());
    List<volScalarField::Boundary*> bY(Y.size());
    forAll(bY, ns)
    {
        bY[ns] = &Y[ns].boundaryFieldRef();
        //bY.set(ns, &Y[ns].boundaryFieldRef());
    }

    //PtrList<volScalarField::Boundary> bYoutput(Youtput.size());
    List<volScalarField::Boundary*> bYoutput(Youtput.size());
    forAll(bYoutput, ns)
    {
        bYoutput[ns] = &Youtput[ns].boundaryFieldRef();
    }
   /* PtrList<volScalarField::Boundary> bY(Y.size());
    forAll(bY, ns)
    {
        bY.set
        (
            ns, 
            new volScalarField::Boundary(Y[ns].boundaryFieldRef())
        );
    }

    PtrList<volScalarField::Boundary> bYoutput(Youtput.size());
    forAll(bYoutput, ns)
    {
        bYoutput.set
        (
            ns, 
            new volScalarField::Boundary(Youtput[ns].boundaryFieldRef())
        );
    }
    */
    forAll(Z.boundaryField(), patchi)
    {
        forAll(Z.boundaryField()[patchi],facei)
        {
            scalar ci = min(max(C.boundaryField()[patchi][facei], 0), 1.0);
            scalar zi = min(max(Z.boundaryField()[patchi][facei], ZMin_), ZMax_);
            scalar Tui = min(max(Tu.boundaryField()[patchi][facei], TMin_), TMax_);
            scalar pi = min(max(p.boundaryField()[patchi][facei], pMin_), pMax_);

            label ipPrev, ipNext;
            getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

            label icPrev, icNext;
            getClosestIndexes(icPrev, icNext, ci, cInterval_, 0, 1);

            label izPrev, izNext;
            getClosestIndexes(izPrev, izNext, zi, zInterval_, ZMin_, ZMax_);

            label ituPrev, ituNext;
            getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);

            scalarField interpData = multiLinearInterpolation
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
                ci,
                tableData_
            );

            forAll(Y, i)
            {
                //Y[i].boundaryFieldRef()[patchi][facei] = 0.0;
                (*bY[i])[patchi][facei] = 0.0;
                //bY[i][patchi][facei] = 0.0;
            }

            //Y[fuelIndexes_[0]].boundaryFieldRef()[patchi][facei] = interpData[2+virtualIndexing::fuel];
            //Y[o2Index_].boundaryFieldRef()[patchi][facei] = interpData[2+virtualIndexing::O2];
            //Y[n2Index_].boundaryFieldRef()[patchi][facei] = interpData[2+virtualIndexing::N2];
            //Y[co2Index_].boundaryFieldRef()[patchi][facei] = interpData[2+virtualIndexing::CO2];
            //Y[h2oIndex_].boundaryFieldRef()[patchi][facei] = interpData[2+virtualIndexing::H2O];
            //Y[h2Index_].boundaryFieldRef()[patchi][facei] = interpData[2+virtualIndexing::H2];
            //Y[coIndex_].boundaryFieldRef()[patchi][facei] = interpData[2+virtualIndexing::CO];

         /*   bY[fuelIndexes_[0]][patchi][facei] = interpData[2+virtualIndexing::fuel];
            bY[o2Index_][patchi][facei] = interpData[2+virtualIndexing::O2];
            bY[n2Index_][patchi][facei] = interpData[2+virtualIndexing::N2];
            bY[co2Index_][patchi][facei] = interpData[2+virtualIndexing::CO2];
            bY[h2oIndex_][patchi][facei] = interpData[2+virtualIndexing::H2O];
            bY[h2Index_][patchi][facei] = interpData[2+virtualIndexing::H2];
            bY[coIndex_][patchi][facei] = interpData[2+virtualIndexing::CO];*/
            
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
                
                //Info << "bYoutput[i][patchi][facei]" << (*bYoutput[i])[patchi][facei] <<endl;
                
               // Info << "Youtput[i][patchi][facei]" << Youtput[i].boundaryField()[patchi][facei] <<endl;
            }

        }
    }
    
   /* forAll(bY, ns)
    {
        Y[ns].boundaryFieldRef() = bY[ns];
    }
    
    forAll(bYoutput, ns)
    {
        Youtput[ns].boundaryFieldRef() = bYoutput[ns];
    }*/
    
    forAll(Y, i)
    {
        Y[i].correctBoundaryConditions();
    }

}

Foam::volScalarField Foam::definedPSRflameletLibrary::pv2Source
(
    const scalar& deltaT,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& ChiSt,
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
            "definedPSRflameletLibrary::pv2s",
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

Foam::tmp<volScalarField> Foam::definedPSRflameletLibrary::pvSource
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
    tmp<volScalarField> tpvDot
    (
        new volScalarField
        (
            IOobject
            (
                "definedPSRflameletLibrary::pvs",
                Z.time().timeName(),
                Z.time(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            Z.mesh(),
    //        dimensionedScalar("zero", dimless/dimTime, 0.0),
            dimensionedScalar("zero", dimDensity/dimTime, 0.0),
            zeroGradientFvPatchScalarField::typeName
        )
    );


    volScalarField& pvDot = tpvDot.ref();

    //scalar maxPVS = -GREAT;
    //scalar minPVS = GREAT;
    //scalar cAtMaxPVS = 0;
    //scalar ZATMaxPVS = 0;
    //scalar TATMaxPVS = 0;

    //scalar cAtMinPVS = 0;
    //scalar ZATMinPVS = 0;
    //scalar TATMinPVS = 0;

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

            if(!rhoInPvSource_)
            {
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
                //scalar cSize = cInterval_.size();
                //scalar dPv1 = GREAT;

                //scalar dtStep = deltaT/10.0;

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

                    if(pvSourceFromTime_)
                    {

                        scalar t0 = interpolateCDot
                        (
                            icPrev,
                            icPrev,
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
                            tableData_[tableData_.size()-5] // modified
                        );

                        scalar t1 = interpolateCDot
                        (
                            min(cInterval_.size()-1, icPost),
                            min(cInterval_.size()-1, icPost),
                            izPrev,
                            izNext,
                            ituPrev,
                            ituNext,
                            ipPrev,
                            ipNext,
                            pi,
                            Tui,
                            zi,
                            cInterval_[min(cInterval_.size()-1, max(icNext, icPrev+1))],
                            tableData_[tableData_.size()-5] // modified
                        );

                        scalar c1 = cInterval_[min(cInterval_.size()-1, icPost)];
                        scalar c0 = cInterval_[icPrev];

                        //preC1 = c1;
                        //preC0 = c0;

                        if(!useNormalizedC_)
                        {
                            c1 *= (cMax - cMin);
                            c1 += cMin;

                            c0 *= (cMax - cMin);
                            c0 += cMin;
                        }

                        cDot = (c1-c0)/((t1-t0)+VSMALL);

                        scalar pv1Star = pv0 + cDot * curDt;

                        if(pv1Star > c1)
                        {
                            scalar dtStar = (c1-pv0)*(t1-t0)/max((c1-c0), SMALL);
                            //curDt = min(timeLeft, max(1e-2*deltaT, dtStar));
                            curDt = min(timeLeft, min(ATOL_*deltaT, dtStar));
                        }

                        if((t1 - t0) < SMALL)
                        {
                            cDot = 0.0;
                        }

                    }
                    else
                    {


/*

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
                            pi,
                            Tui,
                            zi,
                            cInterval_[icPrev],
    //                        pv1Normalized,
                            tableData_[0] // modified
                        );


                        scalar c1 = cInterval_[min(cInterval_.size()-1, icPost)];
                        scalar c0 = cInterval_[icPrev];


                        scalar pv1Star = pv0 + cDot * curDt;
                        if(pv1Star > c1)
                        {
                            scalar dtStar = (c1-pv0)/max(cDot, VSMALL);
                            curDt = min(timeLeft, max(ATOL_*deltaT, dtStar));
                        }
                        //curDt = dtStep;

                    }

                    pv0 = pv1;
                    pv1 = pv1 + cDot * curDt;

                    pv1Normalized = pv1;

                    timeLeft -= curDt;

                    nSteps++;
*/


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
                            pi,
                            Tui,
                            zi,
                            cInterval_[icPrev],
    //                        pv1Normalized,
                            nonNormalizedCdot // modified
                        );

                        scalar c1 = cInterval_[min(cInterval_.size()-1, icPost)] * (cMax - cMin);
                        //scalar c0 = cInterval_[icPrev]  * (cMax - cMin);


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


//                pvDot[celli] = rho.oldTime()[celli]*(pv1 - pv00)*(cMax - cMin)/deltaT;
                pvDot[celli] = rho.oldTime()[celli]*(pv1 - pv00)/deltaT;

                if(useNormalizedC_)
                {
                    pvDot[celli] = rho.oldTime()[celli]*(pv1 - pv00)/max(cMax - cMin, SMALL)/deltaT;
                }
/*
                scalarField interpData = multiLinearInterpolation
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
                    pv1Normalized,
                    tableData_
                );

                scalarField Yi(gasProperties.size(),0);

                Yi[fuelIndexes_[0]] = interpData[2+virtualIndexing::fuel];
                Yi[o2Index_] = interpData[2+virtualIndexing::O2];
                Yi[n2Index_] = interpData[2+virtualIndexing::N2];
                Yi[co2Index_] = interpData[2+virtualIndexing::CO2];
                Yi[h2oIndex_] = interpData[2+virtualIndexing::H2O];
                Yi[h2Index_] = interpData[2+virtualIndexing::H2];
                Yi[coIndex_] = interpData[2+virtualIndexing::CO];

                gasHThermoPhysics mixture = 0.0 * gasProperties[0];

                forAll(Yi, ns)
                {
                    mixture += Yi[ns]/gasProperties[ns].W()*gasProperties[ns];
                }

                gasHThermoPhysics mixture0 = 0.0 * gasProperties[0];
                forAll(Yi, ns)
                {
                    mixture0 += Y[ns][celli]/gasProperties[ns].W()*gasProperties[ns];
                }

                scalar Tnew = mixture.THa(h[celli], pi, Tui);
                scalar rhoNew = mixture.rho(pi, Tnew);
                scalar HcNew = mixture.Hc();

                scalar Told = mixture0.THa(h[celli], pi, Tui);
                scalar rhoOld = mixture0.rho(pi, Tnew);
                scalar HcOld = mixture.Hc();

                pvDot[celli] = -(rhoNew*HcNew - rhoOld*HcOld)/deltaT;
*/

            }
            else
            {

                getClosestIndexes(icPrev, icNext, max(pv1Normalized, minCForCDot_), cInterval_, 0, 1);

                label icPost = icNext;

                if(icNext == icPrev)
                {
                    icPost = icPrev+1;
                }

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
                    pi,
                    Tui,
                    zi,
                    pv0,
                    tableData_[tableData_.size() - 2] // modified
                );

                scalar cDot = interpolateCDot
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
        //            pv1Normalized,
                    tableData_[0] // modified
                );

                // TL modified, interpolating already the non-normalized progress variable
                pvDot[celli] = cDot*(cMax - cMin);


                scalar c1 = cInterval_[min(cInterval_.size()-1, icPost+1)];
                //scalar c0 = pv0;

                scalar maxPvDot = (rho[celli] * c1 - rho.oldTime()[celli] * ci)*(cMax - cMin)/deltaT;

                pvDot[celli] = min(pvDot[celli], maxPvDot);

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
/*
    Pout << "min PVS = " << minPVS << ", at c = " << cAtMinPVS << ", Z = " << ZATMinPVS << ", T = " << TATMinPVS << endl;
    Pout << "max PVS = " << maxPVS << ", at c = " << cAtMaxPVS << ", Z = " << ZATMaxPVS << ", T = " << TATMaxPVS << endl;
*/
    return tpvDot;
}


Foam::volScalarField Foam::definedPSRflameletLibrary::dcdp
(
    const scalar& deltaT,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& ChiSt,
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
            "definedPSRflameletLibrary::dcdp",
            Z.time().timeName(),
            Z.time(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("zero", dimless/p.dimensions(), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    //scalar maxPVS = -GREAT;
    //scalar minPVS = GREAT;
    //scalar cAtMaxPVS = 0;
    //scalar ZATMaxPVS = 0;
    //scalar TATMaxPVS = 0;

    //scalar cAtMinPVS = 0;
    //scalar ZATMinPVS = 0;
    //scalar TATMinPVS = 0;

    forAll(Z, celli)
    {

        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi = min(max(Z[celli], ZMin_), ZMax_);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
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
        //scalar pv00 = ci;
        //scalar pv1 = ci;

        getClosestIndexes(icPrev, icNext, pv0, cInterval_, 0, 1);

        scalar dp = 1e5;
        scalar p0 = p[celli] - dp;
        scalar p1 = p[celli] + dp;

        scalar t0 = interpolateCDot
        (
            icPrev,
            icNext,
            izPrev,
            izNext,
            ituPrev,
            ituNext,
            ipPrev,
            ipNext,
            p0,
            Tui,
            zi,
            pv0,
            tableData_[tableData_.size()-3] // modified
        );

        scalar t1 = interpolateCDot
        (
            icPrev,
            icNext,
            izPrev,
            izNext,
            ituPrev,
            ituNext,
            ipPrev,
            ipNext,
            p1,
            Tui,
            zi,
            pv0,
            tableData_[tableData_.size()-3] // modified
        );


        scalar dtdp = (t0 - t1)/(p0 - p1);

        dcdp[celli] = dtdp*pvS[celli];
    }

    return dcdp;
}



Foam::volScalarField Foam::definedPSRflameletLibrary::cMax
(
    const scalar& deltaT,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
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
            "definedPSRflameletLibrary::cMax",
            Z.time().timeName(),
            Z.time(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
//        fixedValueFvPatchScalarField::typeName
    );

    volScalarField::Boundary& bmaxC = maxC.boundaryFieldRef();
    
    //scalar maxPVS = -GREAT;
    //scalar minPVS = GREAT;
    //scalar cAtMaxPVS = 0;
    //scalar ZATMaxPVS = 0;
    //scalar TATMaxPVS = 0;

    //scalar cAtMinPVS = 0;
    //scalar ZATMinPVS = 0;
    //scalar TATMinPVS = 0;

    forAll(Z, celli)
    {

        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi = min(max(Z[celli], ZMin_), ZMax_);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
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
        scalar pv1 = ci;

        getClosestIndexes(icPrev, icNext, max(pv1, minCForCDot_), cInterval_, 0, 1);

        //label icPost = icNext;

        //if(icNext == icPrev)
        //{
        //    icPost = icPrev+1;
        //}

        maxC[celli] = multiLinearInterpolation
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
            tableData_[tableData_.size() - 2] // modified
        );


    }


    forAll(Z.boundaryField(), patchi)
    {

        forAll(Z.boundaryField()[patchi], facei)
        {

            scalar ci = min(max(C.boundaryField()[patchi][facei], 0), 1.0);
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


            getClosestIndexes(icPrev, icNext, max(pv1, minCForCDot_), cInterval_, 0, 1);

            //label icPost = icNext;

            //if(icNext == icPrev)
            //{
            //    icPost = icPrev+1;
            //}

            bmaxC[patchi][facei] = multiLinearInterpolation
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
                tableData_[tableData_.size() - 2] // modified
            );

        }

    }

    maxC.correctBoundaryConditions();

    return maxC;
}


Foam::volScalarField Foam::definedPSRflameletLibrary::c0
(
    const scalar& deltaT,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& ChiSt,
    const volScalarField& Tu,
    const volScalarField& p,
    volScalarField& Sh
) const
{
    volScalarField initC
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
    );
    
    volScalarField::Boundary& binitC = initC.boundaryFieldRef();

    //scalar maxPVS = -GREAT;
    //scalar minPVS = GREAT;
    //scalar cAtMaxPVS = 0;
    //scalar ZATMaxPVS = 0;
    //scalar TATMaxPVS = 0;

    //scalar cAtMinPVS = 0;
    //scalar ZATMinPVS = 0;
    //scalar TATMinPVS = 0;

    forAll(Z, celli)
    {

        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi = min(max(Z[celli], ZMin_), ZMax_);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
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
        scalar pv1 = ci;

        getClosestIndexes(icPrev, icNext, max(pv1, minCForCDot_), cInterval_, 0, 1);

        //label icPost = icNext;

        //if(icNext == icPrev)
        //{
        //    icPost = icPrev+1;
        //}

        //scalar minPV = 0;

        initC[celli] = multiLinearInterpolation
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
            tableData_[tableData_.size() - 1] // modified
        );

    }

//  boundary field

    forAll(Z.boundaryField(), patchi)
    {

        forAll(Z.boundaryField()[patchi], facei)
        {

            scalar ci = min(max(C.boundaryField()[patchi][facei], 0), 1.0);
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

            getClosestIndexes(icPrev, icNext, max(pv1, minCForCDot_), cInterval_, 0, 1);

            //label icPost = icNext;

            //if(icNext == icPrev)
            //{
            //    icPost = icPrev+1;
            //}

            binitC[patchi][facei] = multiLinearInterpolation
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
                tableData_[tableData_.size() - 1] // modified
            );

        }

    }

    initC.correctBoundaryConditions();
/*
    forAll(initC.boundaryField(), patchi)
    {
        Info << "name = " << initC.mesh().boundary()[patchi].name() << ", value = " << initC.boundaryField()[patchi] << endl;
    }
*/
    return initC;
}




Foam::volScalarField Foam::definedPSRflameletLibrary::ignDly
(
    const scalar& deltaT,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& ChiSt,
    const volScalarField& Tu,
    const volScalarField& p,
    volScalarField& Sh
) const
{
    volScalarField tauDelay
    (
        IOobject
        (
            "definedPSRflameletLibrary::tauDelay",
            Z.time().timeName(),
            Z.time(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("zero", dimTime, 0),
        fixedValueFvPatchScalarField::typeName
    );
    
    volScalarField::Boundary& btauDelay = tauDelay.boundaryFieldRef();

    //scalar maxPVS = -GREAT;
    //scalar minPVS = GREAT;
    //scalar cAtMaxPVS = 0;
    //scalar ZATMaxPVS = 0;
    //scalar TATMaxPVS = 0;

    //scalar cAtMinPVS = 0;
    //scalar ZATMinPVS = 0;
    //scalar TATMinPVS = 0;

    forAll(Z, celli)
    {

        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi = min(max(Z[celli], ZMin_), ZMax_);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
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
        scalar pv1 = ci;

        //scalar timeLeft = deltaT;
        //scalar cSize = cInterval_.size();
        //scalar dPv1 = GREAT;

        getClosestIndexes(icPrev, icNext, max(pv1, minCForCDot_), cInterval_, 0, 1);

        //label icPost = icNext;

        //if(icNext == icPrev)
        //{
        //    icPost = icPrev+1;
        //}

        scalar curTauDelay = 0;

        curTauDelay = multiLinearInterpolation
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
            tableData_[tableData_.size() - 4] // modified
        );

        tauDelay[celli] = curTauDelay;
        if
        (
            Z[celli] > ZMaxForLibrary_
            ||
            Z[celli] < ZMinForLibrary_
            ||
            Tui < tMinForLibrary_
        )
        {
            tauDelay[celli] =  0;
        }

    }

//  boundary field

    forAll(Z.boundaryField(), patchi)
    {

        forAll(Z.boundaryField()[patchi], facei)
        {

            scalar ci = min(max(C.boundaryField()[patchi][facei], 0), 1.0);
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

            //scalar timeLeft = deltaT;
            //scalar cSize = cInterval_.size();
            //scalar dPv1 = GREAT;

            getClosestIndexes(icPrev, icNext, max(pv1, minCForCDot_), cInterval_, 0, 1);

            //label icPost = icNext;

            //if(icNext == icPrev)
            //{
            //    icPost = icPrev+1;
            //}

            scalar curTauDelay = 0;

            curTauDelay = multiLinearInterpolation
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
                tableData_[tableData_.size() - 4] // modified
            );

            btauDelay[patchi][facei] = curTauDelay;

            if
            (
                Z.boundaryField()[patchi][facei] > ZMaxForLibrary_
                ||
                Z.boundaryField()[patchi][facei] < ZMinForLibrary_
                ||
                Tui < tMinForLibrary_
            )
            {
                btauDelay[patchi][facei] =  0;
            }


        }

    }

    tauDelay.correctBoundaryConditions();

    //Info << "tauDelay max = " << max(tauDelay).value() << ", tauDelay min = " << min(tauDelay).value() << endl;

    return tauDelay;
}





Foam::volScalarField Foam::definedPSRflameletLibrary::dlyFunc
(
    const scalar& deltaT,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& ChiSt,
    const volScalarField& Tu,
    const volScalarField& p,
    volScalarField& Sh
) const
{
    volScalarField delayI
    (
        IOobject
        (
            "definedPSRflameletLibrary::delayI",
            Z.time().timeName(),
            Z.time(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("zero", dimless, GREAT),
        fixedValueFvPatchScalarField::typeName
    );

    volScalarField::Boundary& bdelayI = delayI.boundaryFieldRef();
    
    //scalar maxPVS = -GREAT;
    //scalar minPVS = GREAT;
    //scalar cAtMaxPVS = 0;
    //scalar ZATMaxPVS = 0;
    //scalar TATMaxPVS = 0;

    //scalar cAtMinPVS = 0;
    //scalar ZATMinPVS = 0;
    //scalar TATMinPVS = 0;

    forAll(Z, celli)
    {

        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi = min(max(Z[celli], ZMin_), ZMax_);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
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
        scalar pv1 = ci;

        //scalar timeLeft = deltaT;
        //scalar cSize = cInterval_.size();
        //scalar dPv1 = GREAT;

        getClosestIndexes(icPrev, icNext, max(pv1, minCForCDot_), cInterval_, 0, 1);

        //label icPost = icNext;

        //if(icNext == icPrev)
        //{
        //    icPost = icPrev+1;
        //}

        scalar curIFunc = 0;

        curIFunc = multiLinearInterpolation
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
            tableData_[tableData_.size() - 3] // modified
        );

        delayI[celli] = curIFunc;

    }

//  boundary field

    forAll(Z.boundaryField(), patchi)
    {

        forAll(Z.boundaryField()[patchi], facei)
        {

            scalar ci = min(max(C.boundaryField()[patchi][facei], 0), 1.0);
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

            //scalar timeLeft = deltaT;
            //scalar cSize = cInterval_.size();
            //scalar dPv1 = GREAT;

            getClosestIndexes(icPrev, icNext, max(pv1, minCForCDot_), cInterval_, 0, 1);

            //label icPost = icNext;

            //if(icNext == icPrev)
            //{
            //    icPost = icPrev+1;
            //}

            scalar curIFunc = 0;

            curIFunc = multiLinearInterpolation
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
                tableData_[tableData_.size() - 3] // modified
            );

            bdelayI[patchi][facei] = curIFunc;

        }

    }

    delayI.correctBoundaryConditions();

    return delayI;
}



Foam::scalar Foam::definedPSRflameletLibrary::interpolateCDot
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
    const scalarIOList& dataField
) const
{


    scalarField queryPoint(nDimensions_, 0);

    queryPoint[pressure] = p;
    queryPoint[mixtureFraction] = Z;
    queryPoint[temperature] = T;
    queryPoint[progressVariable] = c;

    #include "getDefinedPSRIndexes.H"

    if(tableIndexesSize == 1)
    {
        // compute index and return exact point location
        label curIndexInTable = getTableFullIndex(ipPrev, itPrev, izPrev, icPrev);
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

//    Info << "7" << endl;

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
        activeCoord[i]?
            totalVolume *= mag(dataIntervals_[i][fullIndexes[i][0]] - dataIntervals_[i][fullIndexes[i][1]])
            :
            totalVolume *= 1.0
            ;

        /*
        if(activeCoord[i])
        {

            label prev = fullIndexes[i][0];
            label next = fullIndexes[i][1];

            if(i == temperature && logTemperature_)
            {
                totalVolume *= mag(log(dataIntervals_[i][prev]) - log(dataIntervals_[i][next]));
            }
            else
            {
                totalVolume *= mag(dataIntervals_[i][prev] - dataIntervals_[i][next]);
            }
        }
        */
    }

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

/*
            if(activeCoord[j])
            {
//                weights[i] *= mag(queryPoint[j] - dataIntervals_[j][oppositeIndexes[i][j]]);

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

        interpolatedValue +=
                                weights[i]
                                *
                                dataField
                                [
                                    getTableFullIndex
                                    (
                                        tableIndexes[i][pressure],
                                        tableIndexes[i][temperature],
                                        tableIndexes[i][mixtureFraction],
                                        tableIndexes[i][progressVariable]
                                    )
                                ];


/*
        label curIndexInTable = getTableFullIndex
        (
            tableIndexes[i][pressure],
            tableIndexes[i][temperature],
            tableIndexes[i][mixtureFraction],
            tableIndexes[i][progressVariable]
        );
*/

        //valueAtDataIndex[i] = dataField[curIndexInTable];

/*
        if(!logTime_)
        {
            valueAtDataIndex[i] = dataField[curIndexInTable];
        }
        else
        {
            valueAtDataIndex[i] = log(max(dataField[curIndexInTable], 1e-10));
        }
*/
    }

//    scalar interpolatedValue = sum(weights*valueAtDataIndex)/totalVolume;

/*
    scalar interpolatedValue = 0;
    forAll(weights, i)
    {
        interpolatedValue += weights[i]*dataField[valueIndexes[i]];
    }
*/

    return interpolatedValue/totalVolume;

    //return sum(weights*valueAtDataIndex)/totalVolume;

/*
    if(!logTime_)
    {
        return sum(weights*valueAtDataIndex)/totalVolume;
    }
    else
    {
        return exp(sum(weights*valueAtDataIndex)/totalVolume);
    }
*/

//    return sum(weights*valueAtDataIndex)/totalVolume;
}

Foam::scalar Foam::definedPSRflameletLibrary::multiLinearInterpolation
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
    const scalarIOList& dataField
) const
{

//    Info << "start" << endl;
//    Info << "icPrev = " << icPrev << endl;
//    Info << "icNext = " << icNext << endl;
//    Info << "izPrev = " << izPrev << endl;
//    Info << "izNext = " << izNext << endl;
//    Info << "itPrev = " << itPrev << endl;
//    Info << "itNext = " << itNext << endl;
//    Info << "ipPrev = " << ipPrev<< endl;
//    Info << "p = " << p << ", T = " << T << ", Z = " << Z << ", c = " << c << endl;


    scalarField queryPoint(nDimensions_, 0);

    queryPoint[pressure] = p;
    queryPoint[mixtureFraction] = Z;
    queryPoint[temperature] = T;
    queryPoint[progressVariable] = c;

    #include "getDefinedPSRIndexesPVSource.H"

    if(tableIndexesSize == 1)
    {
        label curIndexInTable = getTableFullIndex(ipPrev, itPrev, izPrev, icPrev);
        return dataField[curIndexInTable];
    }

    #include "calcDefinedPSRWeightsPVSource.H"

    scalarField weights(tableIndexes.size(), 1);
    //scalarField valueAtDataIndex(tableIndexes.size());
    //labelList valueIndexes(tableIndexes.size());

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

/*
        label curIndexInTable = getTableFullIndex
        (
            tableIndexes[i][pressure],
            tableIndexes[i][temperature],
            tableIndexes[i][mixtureFraction],
            tableIndexes[i][progressVariable]
        );
*/
/*
        valueAtDataIndex[i] = dataField
        [
            getTableFullIndex
            (
                tableIndexes[i][pressure],
                tableIndexes[i][temperature],
                tableIndexes[i][mixtureFraction],
                tableIndexes[i][progressVariable]
            )
        ];
*/

/*
        valueIndexes[i] = getTableFullIndex
        (
            tableIndexes[i][pressure],
            tableIndexes[i][temperature],
            tableIndexes[i][mixtureFraction],
            tableIndexes[i][progressVariable]
        );
*/

        interpolatedValue +=
                                weights[i]
                                *
                                dataField
                                [
                                    getTableFullIndex
                                    (
                                        tableIndexes[i][pressure],
                                        tableIndexes[i][temperature],
                                        tableIndexes[i][mixtureFraction],
                                        tableIndexes[i][progressVariable]
                                    )
                                ];

    }

//    scalar interpolatedValue = sum(weights*valueAtDataIndex)/totalVolume;

//    return sum(weights*valueAtDataIndex)/totalVolume;

/*
    forAll(weights, i)
    {
        interpolatedValue += weights[i]*dataField[valueIndexes[i]];
    }
*/

    return interpolatedValue/totalVolume;


}

Foam::scalarField Foam::definedPSRflameletLibrary::multiLinearInterpolation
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
    const PtrList<scalarIOList>& dataFields
) const
{

    scalarField queryPoint(nDimensions_, 0);

    queryPoint[pressure] = p;
    queryPoint[mixtureFraction] = Z;
    queryPoint[temperature] = T;
    queryPoint[progressVariable] = c;

    #include "getDefinedPSRIndexes.H"

    if(tableIndexesSize == 1)
    {
        // compute index and return exact point location
        label curIndexInTable = getTableFullIndex(ipPrev, itPrev, izPrev, icPrev);

        scalarField interpolatedData(dataFields.size());
        forAll(interpolatedData, kk)
        {
            interpolatedData[kk] = dataFields[kk][curIndexInTable];
        }

        return interpolatedData;
    }

    #include "calcDefinedPSRWeights.H"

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

/*
        valueIndexes[i] = getTableFullIndex
        (
            tableIndexes[i][pressure],
            tableIndexes[i][temperature],
            tableIndexes[i][mixtureFraction],
            tableIndexes[i][progressVariable]
        );
*/

        label curTableIndex = getTableFullIndex
                                            (
                                                tableIndexes[i][pressure],
                                                tableIndexes[i][temperature],
                                                tableIndexes[i][mixtureFraction],
                                                tableIndexes[i][progressVariable]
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

/*
        label curIndexInTable = getTableFullIndex
        (
            tableIndexes[i][pressure],
            tableIndexes[i][temperature],
            tableIndexes[i][mixtureFraction],
            tableIndexes[i][progressVariable]
        );

        forAll(valuesAtDataIndex, kk)
        {
            valuesAtDataIndex[kk][i] = dataFields[kk][curIndexInTable];
        }
*/
    }

/*
    forAll(interpolatedValues, i)
    {
        forAll(weights, kk)
        {
            interpolatedValues[i] += weights[kk]*dataFields[i][valueIndexes[kk]];
        }
    }
*/
    return interpolatedValues/totalVolume;


}

/*
Foam::label Foam::definedPSRflameletLibrary::getTableFullIndex
(
    label pIndex,
    label tIndex,
    label zIndex,
    label cIndex
) const
{

    label fullI =   cIndex + cSize_*(zIndex+nZIntervals_*(tIndex + pIndex*nTIntervals_));

    return fullI;

}
*/



