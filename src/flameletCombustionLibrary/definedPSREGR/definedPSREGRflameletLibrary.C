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

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

    defineTypeNameAndDebug(definedPSREGRflameletLibrary, 0);

    addToRunTimeSelectionTable
    (
        flameletCombustionLibrary,
        definedPSREGRflameletLibrary,
        dictionary
    );

}

const label definedPSREGRflameletLibrary::nDimensions_(5);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::definedPSREGRflameletLibrary::definedPSREGRflameletLibrary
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
    
    egrFieldName_(libraryDict_.lookupOrDefault<word>("egrFieldName", "transpEGR")),

    zInterval_(settingsDict_.lookup("zValues")),
    tInterval_(settingsDict_.lookup("tValues")),
    pInterval_(settingsDict_.lookup("pValues")),
    egrInterval_(settingsDict_.lookup("egrValues")),

    ZMin_(min(zInterval_)),
    ZMax_(max(zInterval_)),
    TMin_(min(tInterval_)),
    TMax_(max(tInterval_)),
    pMin_(min(pInterval_)),
    pMax_(max(pInterval_)),
    egrMin_(min(egrInterval_)),
    egrMax_(max(egrInterval_)),

    nSubCycles_(libraryDict_.lookupOrDefault("nSubCycles" , 1)),

    cInterval_(settingsDict_.lookup("cValues")),
    c2Interval_(0),
    z2Interval_(0),
    ChiInterval_(0),

    nZIntervals_(zInterval_.size()),
    nTIntervals_(tInterval_.size()),
    nPIntervals_(pInterval_.size()),
    nEGRIntervals_(egrInterval_.size()),
    cSize_(cInterval_.size()),

    stoichiometricMixtureFraction_(readScalar(settingsDict_.lookup("stoichiometricMixtureFraction"))),

    equivMaxForLibrary_(readScalar(libraryDict_.lookup("equivMaxForLibrary"))),
    equivMinForLibrary_(readScalar(libraryDict_.lookup("equivMinForLibrary"))),

    tableData_(0),

    dataIntervals_(5),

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

    ATOL_(readScalar(libraryDict_.lookup("ATOL"))),

    limitRRInPhiRange_(libraryDict_.lookupOrDefault("limitRRInPhiRange", false))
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

    ZMinForRange_ = ZMinForLibrary_;
    ZMaxForRange_ = ZMaxForLibrary_;
    
    if(limitRRInPhiRange_)
    {
        scalar equivMaxForRange(readScalar(libraryDict_.lookup("equivMaxForRange")));
        scalar equivMinForRange(readScalar(libraryDict_.lookup("equivMinForRange")));

        ZMinForRange_ =  equivMinForRange/(equivMinForRange - 1.0 + 1.0/stoichiometricMixtureFraction_);
        ZMaxForRange_ =  equivMaxForRange/(equivMaxForRange - 1.0 + 1.0/stoichiometricMixtureFraction_);

    }
    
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

    word pvTimeName = "pvTime";
    if(libraryDict_.found("pvTimeName"))
    {
        pvTimeName = word(libraryDict_.lookup("pvTimeName"));
    }

    tableData_.set
    (
        curSize,
        new scalarIOList
        (
            IOobject
            (
                pvTimeName,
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
    dataIntervals_.set(4, egrInterval_);

    Info << "TABLE DATA SIZE = " << tableData_.size() << endl;


}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::definedPSREGRflameletLibrary::~definedPSREGRflameletLibrary()
{}

// * * * * * * * * * * * * * * Member functions * * * * * * * * * * * * * * //

void Foam::definedPSREGRflameletLibrary::updateComposition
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

    const volScalarField& egr = Z.mesh().lookupObject<volScalarField>(egrFieldName_);
    
    forAll(Z, celli)
    {

        scalar egri = min(max(egr[celli], egrMin_), egrMax_);
        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi = min(max(Z[celli]/(1.0-egri), ZMin_), ZMax_);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar pi = min(max(p[celli], pMin_), pMax_);
        
        //Info << "EGR in cell = " << celli << " = " << egri << endl; // REMOVE!!  <------

        label ipPrev, ipNext;
        getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

        label iegrPrev, iegrNext;
        getClosestIndexes(iegrPrev, iegrNext, egri, egrInterval_, egrMin_, egrMax_);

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
            iegrPrev,
            iegrNext,
            egri,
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
        
        // REMOVE!!  --->
        /*
        if(egri > 0.95)
        {
            Info << "At EGR = "<< egri*100.0 << " [%]:" << nl
                << " --> " << Y[fuelIndexes_[0]].name() << " = " << Y[fuelIndexes_[0]][celli] << nl
                << " --> " << Y[o2Index_].name() << " = " << Y[o2Index_][celli] << nl              
                << " --> " << Y[n2Index_].name() << " = " << Y[n2Index_][celli] << nl               
                << " --> " << Y[co2Index_].name() << " = " << Y[co2Index_][celli] << nl               
                << " --> " << Y[h2oIndex_].name() << " = " << Y[h2oIndex_][celli] << nl              
                << " --> " << Y[h2Index_].name() << " = " << Y[h2Index_][celli] << nl
                << " --> " << Y[coIndex_].name() << " = " << Y[coIndex_][celli] << endl;
        }
        */
        // REMOVE!!  <------
    }

    PtrList<PtrList<scalarField>> bY(Y.size());
    PtrList<PtrList<scalarField>> bYOutput(Youtput.size());

    forAll(bY, ns)
    {

        bY.set
        (
            ns,
            new PtrList<scalarField>(Y[ns].boundaryField().size())
        );

        forAll(bY[ns],  bfi)
        {
            bY[ns].set
            (
                bfi,
                new scalarField(Y[ns].boundaryField()[bfi].size(), 0)
            );
        }
    }

    forAll(bYOutput, ns)
    {

        bYOutput.set
        (
            ns,
            new PtrList<scalarField>(Youtput[ns].boundaryField().size())
        );

        forAll(bYOutput[ns],  bfi)
        {
            bYOutput[ns].set
            (
                bfi,
                new scalarField(Youtput[ns].boundaryField()[bfi].size(), 0)
            );
        }
    }

    forAll(Z.boundaryField(), patchi)
    {
        forAll(Z.boundaryField()[patchi],facei)
        {
            scalar egri = min(max(egr.boundaryField()[patchi][facei], egrMin_), egrMax_);
            scalar ci = min(max(C.boundaryField()[patchi][facei], 0), 1.0);
            scalar zi = min(max(Z.boundaryField()[patchi][facei]/(1.0 - egri), ZMin_), ZMax_);
            scalar Tui = min(max(Tu.boundaryField()[patchi][facei], TMin_), TMax_);
            scalar pi = min(max(p.boundaryField()[patchi][facei], pMin_), pMax_);

            label ipPrev, ipNext;
            getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

            label iegrPrev, iegrNext;
            getClosestIndexes(iegrPrev, iegrNext, egri, egrInterval_, egrMin_, egrMax_);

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
                iegrPrev,
                iegrNext,
                egri,
                pi,
                Tui,
                zi,
                ci,
                tableData_
            );


            (bY[fuelIndexes_[0]])[patchi][facei] = interpData[2+virtualIndexing::fuel];
            (bY[o2Index_])[patchi][facei] = interpData[2+virtualIndexing::O2];
            (bY[n2Index_])[patchi][facei] = interpData[2+virtualIndexing::N2];
            (bY[co2Index_])[patchi][facei] = interpData[2+virtualIndexing::CO2];
            (bY[h2oIndex_])[patchi][facei] = interpData[2+virtualIndexing::H2O];
            (bY[h2Index_])[patchi][facei] = interpData[2+virtualIndexing::H2];
            (bY[coIndex_])[patchi][facei] = interpData[2+virtualIndexing::CO];

            forAll(Youtput, i)
            {
                (bYOutput[i])[patchi][facei] = interpData[2+nVirtualSpecies+i];
            }
            
            // REMOVE!!  --->
            /*
            Info << "N2 in face = " << facei << " = " << (bY[n2Index_])[patchi][facei] << endl;
            
            if((bY[n2Index_])[patchi][facei] < 0.5)
            {
                Info << "At boundary = "<< Z.mesh().boundary()[patchi].name() << " on face = " << facei << " :" << nl
                    << " --> " << Y[fuelIndexes_[0]].name() << " = " << (bY[fuelIndexes_[0]])[patchi][facei] << nl
                    << " --> " << Y[o2Index_].name() << " = " << (bY[o2Index_])[patchi][facei] << nl              
                    << " --> " << Y[n2Index_].name() << " = " << (bY[n2Index_])[patchi][facei] << nl               
                    << " --> " << Y[co2Index_].name() << " = " << (bY[co2Index_])[patchi][facei] << nl               
                    << " --> " << Y[h2oIndex_].name() << " = " << (bY[h2oIndex_])[patchi][facei] << nl              
                    << " --> " << Y[h2Index_].name() << " = " << (bY[h2Index_])[patchi][facei] << nl
                    << " --> egr value = " << egr.boundaryField()[patchi][facei] << nl
                    << " --> c value = " << C.boundaryField()[patchi][facei] << nl
                    << " --> Z value = " << Z.boundaryField()[patchi][facei] << nl
                    << " --> Tu value = " << Tu.boundaryField()[patchi][facei] << nl
                    << " --> P value = " << p.boundaryField()[patchi][facei] << nl
                    << " --> " << Y[coIndex_].name() << " = " << (bY[coIndex_])[patchi][facei] << endl;
            }
            */
            // REMOVE!!  <------

        }
    }

    forAll(Y, i)
    {
        volScalarField::Boundary& Yib =  Y[i].boundaryFieldRef();
        forAll(Yib, patchi)
        {            
            forAll(Yib[patchi], facei)
            {
                Yib[patchi][facei] = bY[i][patchi][facei];
            }
        }
    }

    forAll(Youtput, i)
    {
        volScalarField::Boundary& Yib =  Youtput[i].boundaryFieldRef();
        forAll(Yib, patchi)
        {
            forAll(Yib[patchi], facei)
            {
                Yib[patchi][facei] = bYOutput[i][patchi][facei];
            }
        }
    }
        
    forAll(Y, i)
    {        
        Y[i].correctBoundaryConditions();
    }
    

}

Foam::volScalarField Foam::definedPSREGRflameletLibrary::pv2Source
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
            "definedPSREGRflameletLibrary::pv2s",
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

Foam::tmp<volScalarField> Foam::definedPSREGRflameletLibrary::pvSource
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
    const volScalarField& egr = Z.mesh().lookupObject<volScalarField>(egrFieldName_);
    
    tmp<volScalarField> tpvDot
    (
        new volScalarField
        (
            IOobject
            (
                "definedPSREGRflameletLibrary::pvs",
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

        scalar egri = min(max(egr[celli], egrMin_), egrMax_);
        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi = min(max(Z[celli]/(1.0 - egri), ZMin_), ZMax_);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar pi = min(max(p[celli], pMin_), pMax_);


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
                    bool jumped = false;
                    
                    scalar ziForCdot = max(ZMinForRange_,min(zi, ZMaxForRange_));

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
                            iegrPrev,
                            iegrNext,
                            egri,
                            pi,
                            Tui,
                            ziForCdot,
                            //zi,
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
                            iegrPrev,
                            iegrNext,
                            egri,
                            pi,
                            Tui,
                            ziForCdot,
                            //zi,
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

                        if( mag(t1 - t0) < VSMALL)
                        {
                            t1 = t0;
                            cDot = 0;
                        }
                        else
                        {
                            cDot = (c1-c0)/((t1-t0)+VSMALL);
                        }


                        scalar pv1Star = pv0 + cDot * curDt;

                        if(pv1Star > c1)
                        {
                            /*
                            scalar dtStar = (c1-pv0)*(t1-t0)/max((c1-c0), SMALL);
                            //curDt = min(timeLeft, max(1e-2*deltaT, dtStar));
                            curDt = min(timeLeft, min(ATOL_*deltaT, dtStar));
                            */

                            scalar dtStar = 0 ;
                            if(pv1Star >= cInterval_[cInterval_.size()-1]*(cMax - cMin))
                            {
                                dtStar = GREAT;
                            }
                            else
                            {
                                scalar dtStar = (c1-pv0)/max(cDot, VSMALL);
                            }


                            //curDt = min(timeLeft, max(SMALL,min(ATOL_*deltaT, dtStar)));

                            curDt = min(timeLeft, min(ATOL_*deltaT, dtStar));
                            //curDt = min(timeLeft, ATOL_*deltaT);
                            jumped = true;

                            //pv1 = c1 + VSMALL;
                            
                            /*
                            Pout << "pv1Star > c1 - VSMALL, pv1 = " << pv1Star
                                    << ", c1 = " << c1
                                    << ", dtStar = " << dtStar
                                    << ", cDot = " << cDot
                                    << ", Z = " <<  zi
                                    << ", pv1 = " <<  pv1
                                    << ", pv0 = " <<  pv0
                                    << ", celli = " <<  celli
                                    << ", t0 = " << t0
                                    << ", t1 = " << t1
                                    << endl;
                            */
                            
                        }

                        if(mag(t1 - t0) < SMALL)
                        {
                            cDot = 0.0;
                        }

                    }
                    else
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
                            iegrPrev,
                            iegrNext,
                            egri,
                            pi,
                            Tui,
                            ziForCdot,
                            //zi,
                            cInterval_[icPrev],
    //                        pv1Normalized,
                            nonNormalizedCdot // modified
                        );

                        scalar c1 = cInterval_[min(cInterval_.size()-1, icPost)] * (cMax - cMin);
                        //scalar c0 = cInterval_[icPrev]  * (cMax - cMin);


                        scalar pv1Star = pv0 + cDot * curDt;

                        if(pv1Star > c1)
                        {
                            
                            /*
                            Pout << "pv1Star > c1 - VSMALL, pv1 = " << pv1Star
                                    << ", c1 = " << c1
                                    //<< ", dtStar = " << dtStar
                                    << ", cDot = " << cDot
                                    << ", Z = " <<  zi
                                    << ", pv1 = " <<  pv1
                                    << ", pv0 = " <<  pv0
                                    << ", celli = " <<  celli
                                    << endl;
                            */
                            
                            scalar dtStar = 0;

                            if(pv1Star >= cInterval_[cInterval_.size()-1]*(cMax - cMin))
                            {
                                dtStar = GREAT;
                            }
                            else
                            {
                                dtStar = (c1-pv0)/max(cDot, SMALL);
                            }
                            //Pout << "dtStar = " << dtStar << endl;

                            //curDt = min(timeLeft, max(SMALL,min(ATOL_*deltaT, dtStar)));

                            curDt = min(timeLeft, min(ATOL_*deltaT, dtStar));
                            //curDt = min(timeLeft, ATOL_*deltaT);
                            jumped = true;

                            //pv1 = c1 + VSMALL;


                        }

                    }

                    pv0 = pv1;

                    pv1 = pv1 + cDot * curDt;

                    pv1Normalized = (pv1)/max(cMax-cMin, SMALL);
                    pv1Normalized = max(min(pv1Normalized, 1.0), 0.0);

                    timeLeft -= curDt;

                    nSteps++;

                }

                pvDot[celli] = rho.oldTime()[celli]*(pv1 - pv00)/deltaT;

                if(useNormalizedC_)
                {
                    pvDot[celli] = rho.oldTime()[celli]*(pv1 - pv00)/max(cMax - cMin, SMALL)/deltaT;
                }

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

    }

    return tpvDot;

}


Foam::volScalarField Foam::definedPSREGRflameletLibrary::dcdp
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
    const volScalarField& egr = Z.mesh().lookupObject<volScalarField>(egrFieldName_);
    
    volScalarField dcdp
    (
        IOobject
        (
            "definedPSREGRflameletLibrary::dcdp",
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

        scalar egri = min(max(egr[celli], egrMin_), egrMax_);
        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi = min(max(Z[celli]/(1.0 - egri), ZMin_), ZMax_);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar pi = min(max(p[celli], pMin_), pMax_);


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
            iegrPrev,
            iegrNext,
            egri,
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
            iegrPrev,
            iegrNext,
            egri,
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



Foam::tmp<volScalarField> Foam::definedPSREGRflameletLibrary::cMax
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

    const volScalarField& egr = Z.mesh().lookupObject<volScalarField>(egrFieldName_);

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
        )
    );
    volScalarField& maxC = tmaxC.ref();
    volScalarField::Boundary& bmaxC = maxC.boundaryFieldRef();

    //Info << "Foam::definedPSREGRflameletLibrary::cMax, maxC size = " << maxC.size() << ", Tu size = " << Tu.size() << endl;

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

        scalar egri = min(max(egr[celli], egrMin_), egrMax_);
        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi = min(max(Z[celli]/(1.0 - egri), ZMin_), ZMax_);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar pi = min(max(p[celli], pMin_), pMax_);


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
            iegrPrev,
            iegrNext,
            egri,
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

            scalar egri = min(max(egr.boundaryField()[patchi][facei], egrMin_), egrMax_);
            scalar ci = min(max(C.boundaryField()[patchi][facei], 0), 1.0);
            scalar zi = min(max(Z.boundaryField()[patchi][facei]/(1.0 - egri), ZMin_), ZMax_);
            scalar Tui = min(max(Tu.boundaryField()[patchi][facei], TMin_), TMax_);
            scalar pi = min(max(p.boundaryField()[patchi][facei], pMin_), pMax_);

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
                iegrPrev,
                iegrNext,
                egri,
                pi,
                Tui,
                zi,
                pv0,
                tableData_[tableData_.size() - 2] // modified
            );

        }

    }

    maxC.correctBoundaryConditions();

    return tmaxC;

}


Foam::tmp<volScalarField> Foam::definedPSREGRflameletLibrary::c0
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

    const volScalarField& egr = Z.mesh().lookupObject<volScalarField>(egrFieldName_);

    tmp<volScalarField> tinitC
    (
        new volScalarField
        (
            IOobject
            (
                "definedPSREGRflameletLibrary::initC",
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

        scalar egri = min(max(egr[celli], egrMin_), egrMax_);
        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi = min(max(Z[celli]/(1.0 - egri), ZMin_), ZMax_);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar pi = min(max(p[celli], pMin_), pMax_);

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
        scalar pv1 = ci;

        getClosestIndexes(icPrev, icNext, max(pv1, minCForCDot_), cInterval_, 0, 1);

        label icPost = icNext;

        if(icNext == icPrev)
        {
            icPost = icPrev+1;
        }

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
            iegrPrev,
            iegrNext,
            egri,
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

            scalar egri = min(max(egr.boundaryField()[patchi][facei], egrMin_), egrMax_);
            scalar ci = min(max(C.boundaryField()[patchi][facei], 0), 1.0);
            scalar zi = min(max(Z.boundaryField()[patchi][facei]/(1.0 - egri), ZMin_), ZMax_);
            scalar Tui = min(max(Tu.boundaryField()[patchi][facei], TMin_), TMax_);
            scalar pi = min(max(p.boundaryField()[patchi][facei], pMin_), pMax_);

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
            scalar pv1 = ci;

            getClosestIndexes(icPrev, icNext, max(pv1, minCForCDot_), cInterval_, 0, 1);

            label icPost = icNext;

            if(icNext == icPrev)
            {
                icPost = icPrev+1;
            }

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
                iegrPrev,
                iegrNext,
                egri,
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
    return tinitC;

}




Foam::volScalarField Foam::definedPSREGRflameletLibrary::ignDly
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

    const volScalarField& egr = Z.mesh().lookupObject<volScalarField>(egrFieldName_);
    
    volScalarField tauDelay
    (
        IOobject
        (
            "definedPSREGRflameletLibrary::tauDelay",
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

        scalar egri = min(max(egr[celli], egrMin_), egrMax_);
        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi = min(max(Z[celli]/(1.0 - egri), ZMin_), ZMax_);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar pi = min(max(p[celli], pMin_), pMax_);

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
            iegrPrev,
            iegrNext,
            egri,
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

            scalar egri = min(max(egr.boundaryField()[patchi][facei], egrMin_), egrMax_);
            scalar ci = min(max(C.boundaryField()[patchi][facei], 0), 1.0);
            scalar zi = min(max(Z.boundaryField()[patchi][facei]/(1.0 - egri), ZMin_), ZMax_);
            scalar Tui = min(max(Tu.boundaryField()[patchi][facei], TMin_), TMax_);
            scalar pi = min(max(p.boundaryField()[patchi][facei], pMin_), pMax_);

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
                iegrPrev,
            	iegrNext,
            	egri,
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





Foam::volScalarField Foam::definedPSREGRflameletLibrary::dlyFunc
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

    const volScalarField& egr = Z.mesh().lookupObject<volScalarField>(egrFieldName_);
    
    volScalarField delayI
    (
        IOobject
        (
            "definedPSREGRflameletLibrary::delayI",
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

        scalar egri = min(max(egr[celli], egrMin_), egrMax_);
        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi = min(max(Z[celli], ZMin_)/(1.0 - egri), ZMax_);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar pi = min(max(p[celli], pMin_), pMax_);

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
            iegrPrev,
            iegrNext,
            egri,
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

            scalar egri = min(max(egr.boundaryField()[patchi][facei], egrMin_), egrMax_);
            scalar ci = min(max(C.boundaryField()[patchi][facei], 0), 1.0);
            scalar zi = min(max(Z.boundaryField()[patchi][facei]/(1.0 - egri), ZMin_), ZMax_);
            scalar Tui = min(max(Tu.boundaryField()[patchi][facei], TMin_), TMax_);
            scalar pi = min(max(p.boundaryField()[patchi][facei], pMin_), pMax_);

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
                iegrPrev,
            	iegrNext,
            	egri,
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



Foam::scalar Foam::definedPSREGRflameletLibrary::interpolateCDot
(
    label icPrev,
    label icNext,
    label izPrev,
    label izNext,
    label itPrev,
    label itNext,
    label ipPrev,
    label ipNext,
    label iegrPrev,
    label iegrNext,
    scalar egr,
    scalar p,
    scalar T,
    scalar Z,
    scalar c,
    const scalarIOList& dataField
) const
{


    scalarField queryPoint(nDimensions_, 0);

    queryPoint[exhaustGasRecirculation] = egr;
    queryPoint[pressure] = p;
    queryPoint[mixtureFraction] = Z;
    queryPoint[temperature] = T;
    queryPoint[progressVariable] = c;

    #include "getDefinedPSRIndexesEGR.H"

    if(tableIndexesSize == 1)
    {
        // compute index and return exact point location
        label curIndexInTable = getTableFullIndex(iegrPrev, ipPrev, itPrev, izPrev, icPrev);
        return dataField[curIndexInTable];
    }

    PtrList<labelList> fullIndexes(5);
    forAll(fullIndexes, i)
    {
        fullIndexes.set
        (
            i,
            new labelList(2, -1)
        );
    }

//    Info << "7" << endl;
  
    fullIndexes[exhaustGasRecirculation][0] = iegrPrev;
    fullIndexes[exhaustGasRecirculation][1] = iegrNext;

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
                                        tableIndexes[i][exhaustGasRecirculation],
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

Foam::scalar Foam::definedPSREGRflameletLibrary::multiLinearInterpolation
(
    label icPrev,
    label icNext,
    label izPrev,
    label izNext,
    label itPrev,
    label itNext,
    label ipPrev,
    label ipNext,
    label iegrPrev,
    label iegrNext,
    scalar egr,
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

    queryPoint[exhaustGasRecirculation] = egr;
    queryPoint[pressure] = p;
    queryPoint[mixtureFraction] = Z;
    queryPoint[temperature] = T;
    queryPoint[progressVariable] = c;

    #include "getDefinedPSRIndexesPVSourceEGR.H"

    if(tableIndexesSize == 1)
    {
        label curIndexInTable = getTableFullIndex(iegrPrev, ipPrev, itPrev, izPrev, icPrev);
        return dataField[curIndexInTable];
    }

    #include "calcDefinedPSRWeightsPVSourceEGR.H"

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
                                        tableIndexes[i][exhaustGasRecirculation],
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

Foam::scalarField Foam::definedPSREGRflameletLibrary::multiLinearInterpolation
(
    label icPrev,
    label icNext,
    label izPrev,
    label izNext,
    label itPrev,
    label itNext,
    label ipPrev,
    label ipNext,
    label iegrPrev,
    label iegrNext,
    scalar egr,
    scalar p,
    scalar T,
    scalar Z,
    scalar c,
    const PtrList<scalarIOList>& dataFields
) const
{

    scalarField queryPoint(nDimensions_, 0);

    queryPoint[exhaustGasRecirculation] = egr;
    queryPoint[pressure] = p;
    queryPoint[mixtureFraction] = Z;
    queryPoint[temperature] = T;
    queryPoint[progressVariable] = c;

    #include "getDefinedPSRIndexesEGR.H"

    if(tableIndexesSize == 1)
    {
        // compute index and return exact point location
        label curIndexInTable = getTableFullIndex(iegrPrev, ipPrev, itPrev, izPrev, icPrev);

        scalarField interpolatedData(dataFields.size());
        forAll(interpolatedData, kk)
        {
            interpolatedData[kk] = dataFields[kk][curIndexInTable];
        }

        return interpolatedData;
    }

    #include "calcDefinedPSRWeightsEGR.H"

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
                                                tableIndexes[i][exhaustGasRecirculation],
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
Foam::label Foam::definedPSREGRflameletLibrary::getTableFullIndex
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



