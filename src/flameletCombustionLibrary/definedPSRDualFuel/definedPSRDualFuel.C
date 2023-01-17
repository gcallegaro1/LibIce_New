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

#include "definedPSRDualFuel.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "IFstream.H"
#include "SortableList.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

    defineTypeNameAndDebug(definedPSRflameletLibraryDualFuel, 0);

    addToRunTimeSelectionTable
    (
        flameletCombustionLibrary,
        definedPSRflameletLibraryDualFuel,
        dictionary
    );

}

const label definedPSRflameletLibraryDualFuel::nDimensions_(5);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::definedPSRflameletLibraryDualFuel::definedPSRflameletLibraryDualFuel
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

    zInterval_1(settingsDict_.lookup("zValues_1")),
    zInterval_2(settingsDict_.lookup("zValues_2")),
    tInterval_(settingsDict_.lookup("tValues")),
    pInterval_(settingsDict_.lookup("pValues")),


    ZMin_1(min(zInterval_1)),
    ZMax_1(max(zInterval_1)),
    ZMin_2(min(zInterval_2)),
    ZMax_2(max(zInterval_2)),
    TMin_(min(tInterval_)),
    TMax_(max(tInterval_)),
    pMin_(min(pInterval_)),
    pMax_(max(pInterval_)),

    nSubCycles_(libraryDict_.lookupOrDefault("nSubCycles" , 1)),

    cInterval_(settingsDict_.lookup("cValues")),
    c2Interval_(0),
    z2Interval_1(0),
    z2Interval_2(0),
    ChiInterval_(0),

    nZIntervals_1(zInterval_1.size()),
    nZIntervals_2(zInterval_2.size()),
    nTIntervals_(tInterval_.size()),
    nPIntervals_(pInterval_.size()),
    cSize_(cInterval_.size()),

    stoichiometricMixtureFraction_1(readScalar(settingsDict_.lookup("stoichiometricMixtureFraction_1"))),
    stoichiometricMixtureFraction_2(readScalar(settingsDict_.lookup("stoichiometricMixtureFraction_2"))),


    equivMaxForLibrary_1(readScalar(libraryDict_.lookup("equivMaxForLibrary1"))),
    equivMinForLibrary_1(readScalar(libraryDict_.lookup("equivMinForLibrary1"))),
    equivMaxForLibrary_2(readScalar(libraryDict_.lookup("equivMaxForLibrary2"))),
    equivMinForLibrary_2(readScalar(libraryDict_.lookup("equivMinForLibrary2"))),

    tableData_(0),

    dataIntervals_(5),

    logTime_(libraryDict_.lookup("logTime")),
    logTemperature_(libraryDict_.lookup("logTemperature")),
    minCForCDot_(readScalar(libraryDict_.lookup("minCForCDot"))),
    pvSourceFromTime_(libraryDict_.lookup("pvSourceFromTime")),
    useNormalizedC_(false),

    limitIgnitionRange_(false),
    limitPVSourceWithDelay_(false),

    minZIgnitionRange_1(ZMinForLibrary_1),
    maxZIgnitionRange_1(ZMaxForLibrary_1),
    minZIgnitionRange_2(ZMinForLibrary_2),
    maxZIgnitionRange_2(ZMaxForLibrary_2),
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

    ZMinForLibrary_1 =  equivMinForLibrary_1/(equivMinForLibrary_1 - 1.0 + 1.0/stoichiometricMixtureFraction_1);
    ZMaxForLibrary_1 =  equivMaxForLibrary_1/(equivMaxForLibrary_1 - 1.0 + 1.0/stoichiometricMixtureFraction_1);
    ZMinForLibrary_2 =  equivMinForLibrary_2/(equivMinForLibrary_2 - 1.0 + 1.0/stoichiometricMixtureFraction_2);
    ZMaxForLibrary_2 =  equivMaxForLibrary_2/(equivMaxForLibrary_2 - 1.0 + 1.0/stoichiometricMixtureFraction_2);

    Info << "ZMaxForLibrary1 = " << ZMaxForLibrary_1 << ", ZMinForLibrary1 = " << ZMinForLibrary_1 << endl;
    Info << "ZMaxForLibrary2 = " << ZMaxForLibrary_2 << ", ZMinForLibrary2 = " << ZMinForLibrary_2 << endl;

    if(libraryDict_.found("tabulateEnthalpy"))
    {
        tabulateEnthalpy_ = Switch(libraryDict_.lookup("tabulateEnthalpy"));
    }

    if(libraryDict_.found("limitIgnitionRange"))
    {
        limitIgnitionRange_ = Switch(libraryDict_.lookup("limitIgnitionRange"));
    }

    if(libraryDict_.found("minZIgnitionRange1"))
    {
        minZIgnitionRange_1 = readScalar(libraryDict_.lookup("minZIgnitionRange2"));
    }
    if(libraryDict_.found("minZIgnitionRange2"))
    {
        minZIgnitionRange_2 = readScalar(libraryDict_.lookup("minZIgnitionRange2"));
    }
    if(libraryDict_.found("limitPVSourceWithDelay"))
    {
        limitPVSourceWithDelay_ = Switch(libraryDict_.lookup("limitPVSourceWithDelay"));
    }


    if(libraryDict_.found("maxZIgnitionRange1"))
    {
        maxZIgnitionRange_1 = readScalar(libraryDict_.lookup("maxZIgnitionRange1"));
    }
    if(libraryDict_.found("maxZIgnitionRange2"))
    {
        maxZIgnitionRange_2 = readScalar(libraryDict_.lookup("maxZIgnitionRange2"));
    }

    if(libraryDict_.found("minCOutOfIgnitionRange"))
    {
        minCOutOfIgnitionRange_ = readScalar(libraryDict_.lookup("minCOutOfIgnitionRange"));
    }

    Info << "ZMinForLibrary1 is " << ZMinForLibrary_1 << endl;
    Info << "ZMinForLibrary2 is " << ZMinForLibrary_2 << endl;

    Info << "stoichiometricMixtureFraction Fuel1 is " << stoichiometricMixtureFraction_1 << endl;
    Info << "stoichiometricMixtureFraction Fuel2 is " << stoichiometricMixtureFraction_2 << endl;

    label nOutputSpecies = outputSpecies_.size();

    label curLabel = 0;

    label curSize = tableData_.size();

    tableData_.setSize(curSize+1);

    Info << "tableData_.setSize "<< tableData_.size()<< endl;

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

    Info << "tableData_.setSize "<< tableData_.size()<< endl;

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

    scalar curEnd = curLabel + nVirtualSpeciesDualFuel;

    Info << "nVirtualSpecies: "<< nVirtualSpeciesDualFuel<< endl;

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

        Info << "Local label is " << localLabel
                << ", max = " << max(tableData_[curSize])
                << ", min = " << min(tableData_[curSize]) << endl;

        localLabel++;



    }

    Info << "tableData_.setSize "<< tableData_.size()<< endl;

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
Info << "tableData_.setSize "<< tableData_.size()<< endl;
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

Info << "tableData_.setSize "<< tableData_.size()<< endl;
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

Info << "tableData_.setSize "<< tableData_.size()<< endl;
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

Info << "tableData_.setSize "<< tableData_.size()<< endl;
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

Info << "tableData_.setSize "<< tableData_.size()<< endl;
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
Info << "tableData_.setSize "<< tableData_.size()<< endl;
    dataIntervals_.set(0, cInterval_);
    dataIntervals_.set(1, zInterval_2);
    dataIntervals_.set(2, zInterval_1);
    dataIntervals_.set(3, tInterval_);
    dataIntervals_.set(4, pInterval_);

    Info << "TABLE DATA SIZE = " << tableData_.size() << endl;


}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::definedPSRflameletLibraryDualFuel::~definedPSRflameletLibraryDualFuel()
{}

// * * * * * * * * * * * * * * Member functions * * * * * * * * * * * * * * //

void Foam::definedPSRflameletLibraryDualFuel::updateComposition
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

    const volScalarField& ZFuel1 = Z.mesh().lookupObject<volScalarField>("ZFuel1");
    const volScalarField& ZFuel2 = Z.mesh().lookupObject<volScalarField>("ZFuel2");

/*
    Info << "Fuel1 " << Y[fuelIndexes_[0]].name() << ", ZMin_1 = " << ZMin_1 << endl;
    Info << "Fuel2 " << Y[fuelIndexes_[1]].name() << ", ZMin_2 = " << ZMin_2 << endl;

    Info << "fuelIndexes_[0] = " << fuelIndexes_[0] << ", 2+virtualIndexing::premixedFuel = " << 2+virtualIndexing::premixedFuel << endl;
    Info << "fuelIndexes_[1] = " << fuelIndexes_[1] << ", 2+virtualIndexing::fuel = " << 2+virtualIndexing::fuel << endl;

    Info << "o2Index_ = " << o2Index_ << ", 2+virtualIndexing::O2 = " << 2+virtualIndexing::O2 << endl;
    Info << "n2Index_ = " << o2Index_ << ", 2+virtualIndexing::N2 = " << 2+virtualIndexing::N2 << endl;
    Info << "co2Index_ = " << o2Index_ << ", 2+virtualIndexing::CO2 = " << 2+virtualIndexing::CO2 << endl;
    Info << "h2oIndex_ = " << o2Index_ << ", 2+virtualIndexing::H2O = " << 2+virtualIndexing::H2O << endl;
    Info << "h2Index_ = " << o2Index_ << ", 2+virtualIndexing::H2 = " << 2+virtualIndexing::H2 << endl;
    Info << "coIndex_ = " << o2Index_ << ", 2+virtualIndexing::CO = " << 2+virtualIndexing::CO << endl;
*/

    forAll(Z, celli)
    {

        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi1 = min(max(ZFuel1[celli], ZMin_1), ZMax_1);
        scalar zi2 = min(max(ZFuel2[celli], ZMin_2), ZMax_2);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar pi = min(max(p[celli], pMin_), pMax_);

        label ipPrev, ipNext;
        getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

        label icPrev, icNext;
        getClosestIndexes(icPrev, icNext, ci, cInterval_, 0, 1);

        label izPrev1, izNext1;
        getClosestIndexes(izPrev1, izNext1, zi1, zInterval_1, ZMin_1, ZMax_1);

        label izPrev2, izNext2;
        getClosestIndexes(izPrev2, izNext2, zi2, zInterval_2, ZMin_2, ZMax_2);

        label ituPrev, ituNext;
        getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);

        scalarField interpData = multiLinearInterpolation
        (
            icPrev,
            icNext,
            izPrev1,
            izNext1,
            izPrev2,
            izNext2,
            ituPrev,
            ituNext,
            ipPrev,
            ipNext,
            pi,
            Tui,
            zi1,
            zi2,
            ci,
            tableData_
        );

        forAll(Y, i)
        {
            Y[i][celli] = 0.0;
        }

        Y[fuelIndexes_[0]][celli] = interpData[2+virtualIndexing::premixedFuel];

        Y[fuelIndexes_[1]][celli] = interpData[2+virtualIndexing::fuel];

        Y[o2Index_][celli] = interpData[2+virtualIndexing::O2];
        Y[n2Index_][celli] = interpData[2+virtualIndexing::N2];
        Y[co2Index_][celli] = interpData[2+virtualIndexing::CO2];
        Y[h2oIndex_][celli] = interpData[2+virtualIndexing::H2O];
        Y[h2Index_][celli] = interpData[2+virtualIndexing::H2];
        Y[coIndex_][celli] = interpData[2+virtualIndexing::CO];

        forAll(Youtput, i)
        {
            Youtput[i][celli] = interpData[2+nVirtualSpeciesDualFuel+i];
        }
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
            scalar ci = min(max(C.boundaryField()[patchi][facei], 0), 1.0);
            scalar zi1 = min(max(ZFuel1.boundaryField()[patchi][facei], ZMin_1), ZMax_1);
            scalar zi2 = min(max(ZFuel2.boundaryField()[patchi][facei], ZMin_2), ZMax_2);
            scalar Tui = min(max(Tu.boundaryField()[patchi][facei], TMin_), TMax_);
            scalar pi = min(max(p.boundaryField()[patchi][facei], pMin_), pMax_);

            label ipPrev, ipNext;
            getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

            label icPrev, icNext;
            getClosestIndexes(icPrev, icNext, ci, cInterval_, 0, 1);

            label izPrev1, izNext1;
            getClosestIndexes(izPrev1, izNext1, zi1, zInterval_1, ZMin_1, ZMax_1);

            label izPrev2, izNext2;
            getClosestIndexes(izPrev2, izNext2, zi2, zInterval_2, ZMin_2, ZMax_2);

            label ituPrev, ituNext;
            getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);

            scalarField interpData = multiLinearInterpolation
            (
                icPrev,
                icNext,
                izPrev1,
                izNext1,
                izPrev2,
                izNext2,
                ituPrev,
                ituNext,
                ipPrev,
                ipNext,
                pi,
                Tui,
                zi1,
                zi2,
                ci,
                tableData_
            );


            /*
            forAll(Y, i)
            {
                Y[i].boundaryFieldRef()[patchi][facei] = 0.0;
            }

            Y[fuelIndexes_[0]].boundaryFieldRef()[patchi][facei] = interpData[2+virtualIndexing::premixedFuel];
            Y[fuelIndexes_[1]].boundaryFieldRef()[patchi][facei] = interpData[2+virtualIndexing::fuel];
            Y[o2Index_].boundaryFieldRef()[patchi][facei] = interpData[2+virtualIndexing::O2];
            Y[n2Index_].boundaryFieldRef()[patchi][facei] = interpData[2+virtualIndexing::N2];
            Y[co2Index_].boundaryFieldRef()[patchi][facei] = interpData[2+virtualIndexing::CO2];
            Y[h2oIndex_].boundaryFieldRef()[patchi][facei] = interpData[2+virtualIndexing::H2O];
            Y[h2Index_].boundaryFieldRef()[patchi][facei] = interpData[2+virtualIndexing::H2];
            Y[coIndex_].boundaryFieldRef()[patchi][facei] = interpData[2+virtualIndexing::CO];

            forAll(Youtput, i)
            {
                Youtput[i].boundaryFieldRef()[patchi][facei] = interpData[2+nVirtualSpeciesDualFuel+i];
            }
            */

            forAll(Y, i)
            {
                bY[i][patchi][facei] = 0.0;
            }

            bY[fuelIndexes_[0]][patchi][facei] = interpData[2+virtualIndexing::premixedFuel];
            bY[fuelIndexes_[1]][patchi][facei] = interpData[2+virtualIndexing::fuel];
            bY[o2Index_][patchi][facei] = interpData[2+virtualIndexing::O2];
            bY[n2Index_][patchi][facei] = interpData[2+virtualIndexing::N2];
            bY[co2Index_][patchi][facei] = interpData[2+virtualIndexing::CO2];
            bY[h2oIndex_][patchi][facei] = interpData[2+virtualIndexing::H2O];
            bY[h2Index_][patchi][facei] = interpData[2+virtualIndexing::H2];
            bY[coIndex_][patchi][facei] = interpData[2+virtualIndexing::CO];

            forAll(Youtput, i)
            {
                bYOutput[i][patchi][facei] = interpData[2+nVirtualSpeciesDualFuel+i];
            }

        }
    }

    forAll(Y, i)
    {
        Y[i].correctBoundaryConditions();
    }

}

Foam::volScalarField Foam::definedPSRflameletLibraryDualFuel::pv2Source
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
            "definedPSRflameletLibraryDualFuel::pv2s",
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

Foam::tmp<volScalarField> Foam::definedPSRflameletLibraryDualFuel::pvSource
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

    const volScalarField& ZFuel1 = Z.mesh().lookupObject<volScalarField>("ZFuel1");
    const volScalarField& ZFuel2 = Z.mesh().lookupObject<volScalarField>("ZFuel2");

    tmp<volScalarField> tpvDot
    (
        new volScalarField
        (
            IOobject
            (
                "definedPSRflameletLibraryDualFuel::pvs",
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


/*
    scalar maxPVS = -GREAT;
    scalar minPVS = GREAT;

    scalar cAtMaxPVS = 0;
    scalar ZATMaxPVS1 = 0;
    scalar ZATMaxPVS2 = 0;
    scalar TATMaxPVS = 0;

    scalar cAtMinPVS = 0;
    scalar ZATMinPVS1 = 0;
    scalar ZATMinPVS2 = 0;
    scalar TATMinPVS = 0;
*/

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
        scalar zi1 = min(max(ZFuel1[celli], ZMin_1), ZMax_1);
        scalar zi2 = min(max(ZFuel2[celli], ZMin_2), ZMax_2);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar pi = min(max(p[celli], pMin_), pMax_);

        label ipPrev, ipNext;
        getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

        label icPrev, icNext;

        label izPrev1, izNext1;
        getClosestIndexes(izPrev1, izNext1, zi1, zInterval_1, ZMin_1, ZMax_1);

        label izPrev2, izNext2;
        getClosestIndexes(izPrev2, izNext2, zi2, zInterval_2, ZMin_2, ZMax_2);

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
                        zi1 > minZIgnitionRange_1
                        &&
                        zi1 < maxZIgnitionRange_1
                    )
                    ||
                    (
                        zi2 > minZIgnitionRange_2
                        &&
                        zi2 < maxZIgnitionRange_2
                    )
                    ||
                    (
                        zi1 < minZIgnitionRange_1
                        &&
                        zi1 > maxZIgnitionRange_1
                        &&
                        ci > minCOutOfIgnitionRange_
                    )
                    ||
                    (
                        zi2 < minZIgnitionRange_2
                        &&
                        zi2 > maxZIgnitionRange_2
                        &&
                        ci > minCOutOfIgnitionRange_
                    )
                )
            );
        }

        if
        (
            (
                zi1 > ZMinForLibrary_1
                &&
                zi1 < ZMaxForLibrary_1
                &&
                Tui > TMin_ -1.0
                &&
                Tui > tMinForLibrary_ -1.0
                &&
                canIgnite
            )
            ||
            (
                zi2 > ZMinForLibrary_2
                &&
                zi2 < ZMaxForLibrary_2
                &&
                Tui > TMin_ -1.0
                &&
                Tui > tMinForLibrary_ -1.0
                &&
                canIgnite
            )
        )
        {

            getClosestIndexes(icPrev, icNext, max(pv1Normalized, minCForCDot_), cInterval_, 0, 1);

            if(!rhoInPvSource_)
            {
                scalar cMin = multiLinearInterpolation
                (
                    icPrev,
                    icNext,
                    izPrev1,
                    izNext1,
                    izPrev2,
                    izNext2,
                    ituPrev,
                    ituNext,
                    ipPrev,
                    ipNext,
                    pi,
                    Tui,
                    zi1,
                    zi2,
                    pv0,
                    tableData_[tableData_.size() - 1] // modified
                );

                scalar cMax = multiLinearInterpolation
                (
                    icPrev,
                    icNext,
                    izPrev1,
                    izNext1,
                    izPrev2,
                    izNext2,
                    ituPrev,
                    ituNext,
                    ipPrev,
                    ipNext,
                    pi,
                    Tui,
                    zi1,
                    zi2,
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
                            izPrev1,
                            izNext1,
                            izPrev2,
                            izNext2,
                            ituPrev,
                            ituNext,
                            ipPrev,
                            ipNext,
                            pi,
                            Tui,
                            zi1,
                            zi2,
                            cInterval_[icPrev],
                            tableData_[tableData_.size()-5] // modified
                        );

                        scalar t1 = interpolateCDot
                        (
                            min(cInterval_.size()-1, icPost),
                            min(cInterval_.size()-1, icPost),
                            izPrev1,
                            izNext1,
                            izPrev2,
                            izNext2,
                            ituPrev,
                            ituNext,
                            ipPrev,
                            ipNext,
                            pi,
                            Tui,
                            zi1,
                            zi2,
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
                            curDt = min(timeLeft, max(ATOL_*deltaT, dtStar));
                        }

                        if((t1 - t0) < SMALL)
                        {
                            cDot = 0.0;
                        }

                    }
                    else
                    {

                         // TL old implementation interpolating the non-normalized source term

                        cDot = interpolateCDot
                        (
                            icPrev,
                            icNext,
                            izPrev1,
                            izNext1,
                            izPrev2,
                            izNext2,
                            ituPrev,
                            ituNext,
                            ipPrev,
                            ipNext,
                            pi,
                            Tui,
                            zi1,
                            zi2,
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
                            curDt = min(timeLeft, max(ATOL_*deltaT, dtStar));
                        }
                        //curDt = dtStep;

                    }

                    pv0 = pv1;
                    pv1 = pv1 + cDot * curDt;

                    pv1Normalized = pv1;

                    timeLeft -= curDt;

                    nSteps++;



                }


//                pvDot[celli] = rho.oldTime()[celli]*(pv1 - pv00)*(cMax - cMin)/deltaT;
                pvDot[celli] = rho.oldTime()[celli]*(pv1 - pv00)/deltaT;

                if(useNormalizedC_)
                {
                    pvDot[celli] = rho.oldTime()[celli]*(pv1 - pv00)/deltaT;
                }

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
                    izPrev1,
                    izNext1,
                    izPrev2,
                    izNext2,
                    ituPrev,
                    ituNext,
                    ipPrev,
                    ipNext,
                    pi,
                    Tui,
                    zi1,
                    zi2,
                    pv0,
                    tableData_[tableData_.size() - 1] // modified
                );

                scalar cMax = multiLinearInterpolation
                (
                    icPrev,
                    icNext,
                    izPrev1,
                    izNext1,
                    izPrev2,
                    izNext2,
                    ituPrev,
                    ituNext,
                    ipPrev,
                    ipNext,
                    pi,
                    Tui,
                    zi1,
                    zi2,
                    pv0,
                    tableData_[tableData_.size() - 2] // modified
                );

                scalar cDot = interpolateCDot
                (
                    icPrev,
                    icNext,
                    izPrev1,
                    izNext1,
                    izPrev2,
                    izNext2,
                    ituPrev,
                    ituNext,
                    ipPrev,
                    ipNext,
                    pi,
                    Tui,
                    zi1,
                    zi2,
                    cInterval_[icPrev],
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

        if(zi1 < ZMinForLibrary_1 && zi2 < ZMinForLibrary_2)
        {
            pvDot[celli] = 0.0;
        }
        if(zi1 > ZMaxForLibrary_2 && zi2 > ZMaxForLibrary_2)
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
            ZATMinPVS1 = zi1;
            ZATMinPVS2 = zi2;
            TATMinPVS = Tui;
        }

        if(pvDot[celli] > maxPVS)
        {
            maxPVS = pvDot[celli];
            cAtMaxPVS = ci;
            ZATMaxPVS1 = zi1;
            ZATMaxPVS2 = zi2;
            TATMaxPVS = Tui;
        }
*/

    }

    return tpvDot;

}


Foam::volScalarField Foam::definedPSRflameletLibraryDualFuel::dcdp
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
    const volScalarField& ZFuel1 = Z.mesh().lookupObject<volScalarField>("ZFuel1");
    const volScalarField& ZFuel2 = Z.mesh().lookupObject<volScalarField>("ZFuel2");

    volScalarField dcdp
    (
        IOobject
        (
            "definedPSRflameletLibraryDualFuel::dcdp",
            Z.time().timeName(),
            Z.time(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("zero", dimless/p.dimensions(), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

/*
    scalar maxPVS = -GREAT;
    scalar minPVS = GREAT;
    scalar cAtMaxPVS = 0;
    scalar ZATMaxPVS1 = 0;
    scalar ZATMaxPVS2 = 0;
    scalar TATMaxPVS = 0;

    scalar cAtMinPVS = 0;
    scalar ZATMinPVS1 = 0;
    scalar ZATMinPVS2 = 0;
    scalar TATMinPVS = 0;
*/

    forAll(Z, celli)
    {

        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi1 = min(max(ZFuel1[celli], ZMin_1), ZMax_1);
        scalar zi2 = min(max(ZFuel2[celli], ZMin_2), ZMax_2);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar pi = min(max(p[celli], pMin_), pMax_);

        label ipPrev, ipNext;
        getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

        label icPrev, icNext;

        label izPrev1, izNext1;
        getClosestIndexes(izPrev1, izNext1, zi1, zInterval_1, ZMin_1, ZMax_1);

        label izPrev2, izNext2;
        getClosestIndexes(izPrev2, izNext2, zi2, zInterval_2, ZMin_2, ZMax_2);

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
            izPrev1,
            izNext1,
            izPrev2,
            izNext2,
            ituPrev,
            ituNext,
            ipPrev,
            ipNext,
            p0,
            Tui,
            zi1,
            zi2,
            pv0,
            tableData_[tableData_.size()-5] // modified ----> 3
        );

        scalar t1 = interpolateCDot
        (
            icPrev,
            icNext,
            izPrev1,
            izNext1,
            izPrev2,
            izNext2,
            ituPrev,
            ituNext,
            ipPrev,
            ipNext,
            p0,
            Tui,
            zi1,
            zi2,
            pv0,
            tableData_[tableData_.size()-5] // modified  ------> 3
        );


        scalar dtdp = (t0 - t1)/(p0 - p1);

        dcdp[celli] = dtdp*pvS[celli];
    }

    return dcdp;
}



Foam::tmp<volScalarField> Foam::definedPSRflameletLibraryDualFuel::cMax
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

    const volScalarField& ZFuel1 = Z.mesh().lookupObject<volScalarField>("ZFuel1");
    const volScalarField& ZFuel2 = Z.mesh().lookupObject<volScalarField>("ZFuel2");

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

    volScalarField::Boundary& bmaxC = maxC.boundaryFieldRef();
    /*
    scalar maxPVS = -GREAT;
    scalar minPVS = GREAT;
    scalar cAtMaxPVS = 0;
    scalar ZATMaxPVS1 = 0;
    scalar ZATMaxPVS2 = 0;
    scalar TATMaxPVS = 0;

    scalar cAtMinPVS = 0;
    scalar ZATMinPVS1 = 0;
    scalar ZATMinPVS2 = 0;
    scalar TATMinPVS = 0;
    */
    forAll(Z, celli)
    {

        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi1 = min(max(ZFuel1[celli], ZMin_1), ZMax_1);
        scalar zi2 = min(max(ZFuel2[celli], ZMin_2), ZMax_2);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar pi = min(max(p[celli], pMin_), pMax_);

        label ipPrev, ipNext;
        getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

        label icPrev, icNext;

        label izPrev1, izNext1;
        getClosestIndexes(izPrev1, izNext1, zi1, zInterval_1, ZMin_1, ZMax_1);

        label izPrev2, izNext2;
        getClosestIndexes(izPrev2, izNext2, zi2, zInterval_2, ZMin_2, ZMax_2);

        label ituPrev, ituNext;
        getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);

        // multi-linear interpolation

        scalar pv0 = ci;
        scalar pv1 = ci;

        //scalar timeLeft = deltaT;
        //scalar cSize = cInterval_.size();
        //scalar dPv1 = GREAT;

        getClosestIndexes(icPrev, icNext, max(pv1, minCForCDot_), cInterval_, 0, 1);
        /*
        label icPost = icNext;

        if(icNext == icPrev)
        {
            icPost = icPrev+1;
        }
        */
        scalar maxPV = 0;


      /*  if(zi1 > SMALL || zi2 > SMALL)
        {
            Info << "icPrev = " << icPrev
            << ", icNext = " << icNext
            << ", icPrev = " << icPrev
            << ", izPrev1 = " << izPrev1
            << ", izPrev2 = " << izPrev2
            << ", izNext1 = " << izNext1
            << ", izNext2 = " << izNext2  << endl;
        }
       */
        maxPV = multiLinearInterpolation
        (
            icPrev,
            icNext,
            izPrev1,
            izNext1,
            izPrev2,
            izNext2,
            ituPrev,
            ituNext,
            ipPrev,
            ipNext,
            pi,
            Tui,
            zi1,
            zi2,
            pv0,
            tableData_[tableData_.size() - 2] // modified
        );

        maxC[celli] = maxPV;

        if(zi1 < ZMinForLibrary_1)
        {
//            maxC[celli] = 0.0;
        }

    }


    forAll(Z.boundaryField(), patchi)
    {

        forAll(Z.boundaryField()[patchi], facei)
        {

            scalar ci = min(max(C.boundaryField()[patchi][facei], 0), 1.0);
            scalar zi1 = min(max(ZFuel1.boundaryField()[patchi][facei], ZMin_1), ZMax_1);
            scalar zi2 = min(max(ZFuel2.boundaryField()[patchi][facei], ZMin_2), ZMax_2);
            scalar Tui = min(max(Tu.boundaryField()[patchi][facei], TMin_), TMax_);
            scalar pi = min(max(p.boundaryField()[patchi][facei], pMin_), pMax_);

            label ipPrev, ipNext;
            getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

            label icPrev, icNext;

            label izPrev1, izNext1;
            getClosestIndexes(izPrev1, izNext1, zi1, zInterval_1, ZMin_1, ZMax_1);

            label izPrev2, izNext2;
            getClosestIndexes(izPrev2, izNext2, zi2, zInterval_2, ZMin_2, ZMax_2);

            label ituPrev, ituNext;
            getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);

            // multi-linear interpolation

            scalar pv0 = ci;
            scalar pv1 = ci;

            //scalar timeLeft = deltaT;
            //scalar cSize = cInterval_.size();
            //scalar dPv1 = GREAT;

            getClosestIndexes(icPrev, icNext, max(pv1, minCForCDot_), cInterval_, 0, 1);
            /*
            label icPost = icNext;

            if(icNext == icPrev)
            {
                icPost = icPrev+1;
            }
            */
            scalar maxPV = 0;

            maxPV = multiLinearInterpolation
            (
                icPrev,
                icNext,
                izPrev1,
                izNext1,
                izPrev2,
                izNext2,
                ituPrev,
                ituNext,
                ipPrev,
                ipNext,
                pi,
                Tui,
                zi1,
                zi2,
                pv0,
                tableData_[tableData_.size() - 2] // modified
            );

            //maxC.boundaryFieldRef()[patchi][facei] = maxPV;
            bmaxC[patchi][facei] = maxPV;

        }

    }

    maxC.correctBoundaryConditions();

    return tmaxC;

}


Foam::tmp<volScalarField> Foam::definedPSRflameletLibraryDualFuel::c0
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

    const volScalarField& ZFuel1 = Z.mesh().lookupObject<volScalarField>("ZFuel1");
    const volScalarField& ZFuel2 = Z.mesh().lookupObject<volScalarField>("ZFuel2");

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

    volScalarField::Boundary& binitC = initC.boundaryFieldRef();
    /*
    scalar maxPVS = -GREAT;
    scalar minPVS = GREAT;
    scalar cAtMaxPVS = 0;
    scalar ZATMaxPVS1 = 0;
    scalar ZATMaxPVS2 = 0;
    scalar TATMaxPVS = 0;

    scalar cAtMinPVS = 0;
    scalar ZATMinPVS1 = 0;
    scalar ZATMinPVS2 = 0;
    scalar TATMinPVS = 0;
    */
    forAll(Z, celli)
    {

        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi1 = min(max(ZFuel1[celli], ZMin_1), ZMax_1);
        scalar zi2 = min(max(ZFuel2[celli], ZMin_2), ZMax_2);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar pi = min(max(p[celli], pMin_), pMax_);

        label ipPrev, ipNext;
        getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

        label icPrev, icNext;

        label izPrev1, izNext1;
        getClosestIndexes(izPrev1, izNext1, zi1, zInterval_1, ZMin_1, ZMax_1);

        label izPrev2, izNext2;
        getClosestIndexes(izPrev2, izNext2, zi2, zInterval_2, ZMin_2, ZMax_2);

        label ituPrev, ituNext;
        getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);

        // multi-linear interpolation

        scalar pv0 = ci;
        scalar pv1 = ci;

        //scalar timeLeft = deltaT;
        //scalar cSize = cInterval_.size();
        //scalar dPv1 = GREAT;

        getClosestIndexes(icPrev, icNext, max(pv1, minCForCDot_), cInterval_, 0, 1);
        /*
        label icPost = icNext;

        if(icNext == icPrev)
        {
            icPost = icPrev+1;
        }
        */
        scalar minPV = 0;

        minPV = multiLinearInterpolation
        (
            icPrev,
            icNext,
            izPrev1,
            izNext1,
            izPrev2,
            izNext2,
            ituPrev,
            ituNext,
            ipPrev,
            ipNext,
            pi,
            Tui,
            zi1,
            zi2,
            pv0,
            tableData_[tableData_.size() - 1] // modified
        );

        initC[celli] = minPV;

        if(zi1 < ZMinForLibrary_1)
        {
//            initC[celli] = 0.0;
        }

    }

//  boundary field

    forAll(Z.boundaryField(), patchi)
    {

        forAll(Z.boundaryField()[patchi], facei)
        {

            scalar ci = min(max(C.boundaryField()[patchi][facei], 0), 1.0);
            scalar zi1 = min(max(ZFuel1.boundaryField()[patchi][facei], ZMin_1), ZMax_1);
            scalar zi2 = min(max(ZFuel2.boundaryField()[patchi][facei], ZMin_2), ZMax_2);
            scalar Tui = min(max(Tu.boundaryField()[patchi][facei], TMin_), TMax_);
            scalar pi = min(max(p.boundaryField()[patchi][facei], pMin_), pMax_);

            label ipPrev, ipNext;
            getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

            label icPrev, icNext;

            label izPrev1, izNext1;
            getClosestIndexes(izPrev1, izNext1, zi1, zInterval_1, ZMin_1, ZMax_1);

            label izPrev2, izNext2;
            getClosestIndexes(izPrev2, izNext2, zi2, zInterval_2, ZMin_2, ZMax_2);

            label ituPrev, ituNext;
            getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);

            // multi-linear interpolation

            scalar pv0 = ci;
            scalar pv1 = ci;

            //scalar timeLeft = deltaT;
            //scalar cSize = cInterval_.size();
            //scalar dPv1 = GREAT;

            getClosestIndexes(icPrev, icNext, max(pv1, minCForCDot_), cInterval_, 0, 1);
            /*
            label icPost = icNext;

            if(icNext == icPrev)
            {
                icPost = icPrev+1;
            }
            */
            scalar minPV = 0;

            minPV = multiLinearInterpolation
            (
                icPrev,
                icNext,
                izPrev1,
                izNext1,
                izPrev2,
                izNext2,
                ituPrev,
                ituNext,
                ipPrev,
                ipNext,
                pi,
                Tui,
                zi1,
                zi2,
                pv0,
                tableData_[tableData_.size() - 1] // modified
            );

            //initC.boundaryFieldRef()[patchi][facei] = minPV;
            binitC[patchi][facei] = minPV;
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




Foam::volScalarField Foam::definedPSRflameletLibraryDualFuel::ignDly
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

    const volScalarField& ZFuel1 = Z.mesh().lookupObject<volScalarField>("ZFuel1");
    const volScalarField& ZFuel2 = Z.mesh().lookupObject<volScalarField>("ZFuel2");

    volScalarField tauDelay
    (
        IOobject
        (
            "definedPSRflameletLibraryDualFuel::tauDelay",
            Z.time().timeName(),
            Z.time(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("zero", dimTime, 0),
        zeroGradientFvPatchScalarField::typeName
    );
    /*
    scalar maxPVS = -GREAT;
    scalar minPVS = GREAT;
    scalar cAtMaxPVS = 0;
    scalar ZATMaxPVS1 = 0;
    scalar ZATMaxPVS2 = 0;
    scalar TATMaxPVS = 0;

    scalar cAtMinPVS = 0;
    scalar ZATMinPVS1 = 0;
    scalar ZATMinPVS2 = 0;
    scalar TATMinPVS = 0;
    */
    forAll(Z, celli)
    {

        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi1 = min(max(ZFuel1[celli], ZMin_1), ZMax_1);
        scalar zi2 = min(max(ZFuel2[celli], ZMin_2), ZMax_2);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar pi = min(max(p[celli], pMin_), pMax_);

        label ipPrev, ipNext;
        getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

        label icPrev, icNext;

        label izPrev1, izNext1;
        getClosestIndexes(izPrev1, izNext1, zi1, zInterval_1, ZMin_1, ZMax_1);

        label izPrev2, izNext2;
        getClosestIndexes(izPrev2, izNext2, zi2, zInterval_2, ZMin_2, ZMax_2);

        label ituPrev, ituNext;
        getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);

        // multi-linear interpolation

        scalar pv0 = ci;
        scalar pv1 = ci;

        //scalar timeLeft = deltaT;
        //scalar cSize = cInterval_.size();
        //scalar dPv1 = GREAT;

        getClosestIndexes(icPrev, icNext, max(pv1, minCForCDot_), cInterval_, 0, 1);

        label icPost = icNext;

        if(icNext == icPrev)
        {
            //scalar ci = min(max(C[celli], 0), 1.0);
            scalar zi1 = min(max(ZFuel1[celli], ZMin_1), ZMax_1);
            scalar zi2 = min(max(ZFuel2[celli], ZMin_2), ZMax_2);
            scalar Tui = min(max(Tu[celli], TMin_), TMax_);
            scalar pi = min(max(p[celli], pMin_), pMax_);

            label ipPrev, ipNext;
            getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

            label icPrev, icNext;
            getClosestIndexes(icPrev, icNext, ci, cInterval_, 0, 1);

            label izPrev1, izNext1;
            getClosestIndexes(izPrev1, izNext1, zi1, zInterval_1, ZMin_1, ZMax_1);

            label izPrev2, izNext2;
            getClosestIndexes(izPrev2, izNext2, zi2, zInterval_2, ZMin_2, ZMax_2);

            label ituPrev, ituNext;
            getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);
            icPost = icPrev+1;
        }

        scalar curTauDelay = 0;

        curTauDelay = multiLinearInterpolation
        (
            icPrev,
            icNext,
            izPrev1,
            izNext1,
            izPrev2,
            izNext2,
            ituPrev,
            ituNext,
            ipPrev,
            ipNext,
            pi,
            Tui,
            zi1,
            zi2,
            pv0,
            tableData_[tableData_.size() - 4] // modified
        );

        tauDelay[celli] = curTauDelay;
        if
        (
            (ZFuel1[celli] > ZMaxForLibrary_1
            &&
            ZFuel2[celli] > ZMaxForLibrary_2)
            ||
            (ZFuel1[celli] < ZMinForLibrary_1
            &&
            ZFuel2[celli] < ZMinForLibrary_2)
            ||
            Tui < tMinForLibrary_
        )
        {
            tauDelay[celli] =  0;
        }

    }


    tauDelay.correctBoundaryConditions();

    //Info << "tauDelay max = " << max(tauDelay).value() << ", tauDelay min = " << min(tauDelay).value() << endl;

    return tauDelay;
}


Foam::volScalarField Foam::definedPSRflameletLibraryDualFuel::dlyFunc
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

    const volScalarField& ZFuel1 = Z.mesh().lookupObject<volScalarField>("ZFuel1");
    const volScalarField& ZFuel2 = Z.mesh().lookupObject<volScalarField>("ZFuel2");

    volScalarField delayI
    (
        IOobject
        (
            "definedPSRflameletLibraryDualFuel::delayI",
            Z.time().timeName(),
            Z.time(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("zero", dimless, GREAT),
        zeroGradientFvPatchScalarField::typeName
    );
    /*
    scalar maxPVS = -GREAT;
    scalar minPVS = GREAT;
    scalar cAtMaxPVS = 0;
    scalar ZATMaxPVS1 = 0;
    scalar ZATMaxPVS2 = 0;
    scalar TATMaxPVS = 0;

    scalar cAtMinPVS = 0;
    scalar ZATMinPVS1 = 0;
    scalar ZATMinPVS2 = 0;
    scalar TATMinPVS = 0;
    */
    forAll(Z, celli)
    {

        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi1 = min(max(ZFuel1[celli], ZMin_1), ZMax_1);
        scalar zi2 = min(max(ZFuel2[celli], ZMin_2), ZMax_2);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar pi = min(max(p[celli], pMin_), pMax_);

        label ipPrev, ipNext;
        getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

        label icPrev, icNext;

        label izPrev1, izNext1;
        getClosestIndexes(izPrev1, izNext1, zi1, zInterval_1, ZMin_1, ZMax_1);

        label izPrev2, izNext2;
        getClosestIndexes(izPrev2, izNext2, zi2, zInterval_2, ZMin_2, ZMax_2);

        label ituPrev, ituNext;
        getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);

        // multi-linear interpolation

        scalar pv0 = ci;
        scalar pv1 = ci;

        //scalar timeLeft = deltaT;
        //scalar cSize = cInterval_.size();
        //scalar dPv1 = GREAT;

        getClosestIndexes(icPrev, icNext, max(pv1, minCForCDot_), cInterval_, 0, 1);
        /*
        label icPost = icNext;

        if(icNext == icPrev)
        {
            icPost = icPrev+1;
        }
        */
        scalar curIFunc = 0;

        curIFunc = multiLinearInterpolation
        (
            icPrev,
            icNext,
            izPrev1,
            izNext1,
            izPrev2,
            izNext2,
            ituPrev,
            ituNext,
            ipPrev,
            ipNext,
            pi,
            Tui,
            zi1,
            zi2,
            pv0,
            tableData_[tableData_.size() - 3] // modified
        );

        delayI[celli] = curIFunc;

    }

    delayI.correctBoundaryConditions();

    return delayI;
}



Foam::scalar Foam::definedPSRflameletLibraryDualFuel::interpolateCDot
(
    label icPrev,
    label icNext,
    label izPrev1,
    label izNext1,
    label izPrev2,
    label izNext2,
    label itPrev,
    label itNext,
    label ipPrev,
    label ipNext,
    scalar p,
    scalar T,
    scalar ZFuel1,
    scalar ZFuel2,
    scalar c,
    const scalarIOList& dataField
) const
{


    scalarField queryPoint(nDimensions_, 0);

    queryPoint[pressure] = p;
    queryPoint[mixtureFraction1] = ZFuel1;
    queryPoint[mixtureFraction2] = ZFuel2;
    queryPoint[temperature] = T;
    queryPoint[progressVariable] = c;

    #include "getDefinedPSRIndexesDualFuel.H"

    if(tableIndexesSize == 1)
    {
        // compute index and return exact point location
        label curIndexInTable = getTableFullIndex(ipPrev, itPrev, izPrev1, izPrev2, icPrev);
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

    fullIndexes[pressure][0] = ipPrev;
    fullIndexes[pressure][1] = ipNext;

    fullIndexes[mixtureFraction1][0] = izPrev1;
    fullIndexes[mixtureFraction1][1] = izNext1;

    fullIndexes[mixtureFraction2][0] = izPrev2;
    fullIndexes[mixtureFraction2][1] = izNext2;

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
                totalVolume *= mag(log(dataIntervals_[i][prev]) - log(dataIntervals_[i][next]));
            }
            else
            {
                totalVolume *= mag(dataIntervals_[i][prev] - dataIntervals_[i][next]);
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
        }

        label curIndexInTable = getTableFullIndex
        (
            tableIndexes[i][pressure],
            tableIndexes[i][temperature],
            tableIndexes[i][mixtureFraction1],
            tableIndexes[i][mixtureFraction2],
            tableIndexes[i][progressVariable]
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

    //scalar interpolatedValue = sum(weights*valueAtDataIndex)/totalVolume;

    if(!logTime_)
    {
        return sum(weights*valueAtDataIndex)/totalVolume;
    }
    else
    {
        return exp(sum(weights*valueAtDataIndex)/totalVolume);
    }


//    return sum(weights*valueAtDataIndex)/totalVolume;
}

Foam::scalar Foam::definedPSRflameletLibraryDualFuel::multiLinearInterpolation
(
    label icPrev,
    label icNext,
    label izPrev1,
    label izNext1,
    label izPrev2,
    label izNext2,
    label itPrev,
    label itNext,
    label ipPrev,
    label ipNext,
    scalar p,
    scalar T,
    scalar ZFuel1,
    scalar ZFuel2,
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
    queryPoint[mixtureFraction1] = ZFuel1;
    queryPoint[mixtureFraction2] = ZFuel2;
    queryPoint[temperature] = T;
    queryPoint[progressVariable] = c;

    #include "getDefinedPSRIndexesPVSourceDualFuel.H"

//    #include "getDefinedPSRIndexes.H"

    if(tableIndexesSize == 1)
    {

        // compute index and return exact point location
        label curIndexInTable = getTableFullIndex(ipPrev, itPrev, izPrev1, izPrev2, icPrev);
        return dataField[curIndexInTable];
    }


    #include "calcDefinedPSRWeightsPVSourceDualFuel.H"
//    #include "calcDefinedPSRWeights.H"

    scalarField weights(tableIndexes.size(), 1);
    scalarField valueAtDataIndex(tableIndexes.size());

    forAll(weights, i)
    {
        forAll(activeCoord, j)
        {
            if(activeCoord[j])
            {
//                Info    << "queryPoint[j] = " << queryPoint[j]
//                        << ", dataIntervals_[i][oppositeIndexes[i][j]] = " << dataIntervals_[j][oppositeIndexes[i][j]] << endl;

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
        }



//        Info << "weights[i] = " << weights[i] << endl;

        label curIndexInTable = getTableFullIndex
        (
            tableIndexes[i][pressure],
            tableIndexes[i][temperature],
            tableIndexes[i][mixtureFraction1],
            tableIndexes[i][mixtureFraction2],
            tableIndexes[i][progressVariable]
        );

//        Info << "curIndexInTable = " << curIndexInTable << endl;

        valueAtDataIndex[i] = dataField[curIndexInTable];


    }

//    Info << "9" << endl;

/*
    forAll(weights, i)
    {
        Info << "weights = " << weights[i]/totalVolume << ", valueAtDataIndex = " << valueAtDataIndex[i] << endl;
    }
*/

   if(totalVolume < SMALL)
    {
        forAll(valueAtDataIndex, i)
        {
            Info << "valueAtDataIndex, i = " << i << ", value = " << valueAtDataIndex[i] << endl;
        }
        Info << "Weights = " << weights << endl;
        Info << "totalVolume = " << totalVolume << endl;
    }

    //scalar interpolatedValue = sum(weights*valueAtDataIndex)/totalVolume;
    //Info << "interpolatedValue = " << interpolatedValue << endl;

    return sum(weights*valueAtDataIndex)/totalVolume;

}

Foam::scalarField Foam::definedPSRflameletLibraryDualFuel::multiLinearInterpolation
(
    label icPrev,
    label icNext,
    label izPrev1,
    label izNext1,
    label izPrev2,
    label izNext2,
    label itPrev,
    label itNext,
    label ipPrev,
    label ipNext,
    scalar p,
    scalar T,
    scalar ZFuel1,
    scalar ZFuel2,
    scalar c,
    const PtrList<scalarIOList>& dataFields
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
    queryPoint[mixtureFraction1] = ZFuel1;
    queryPoint[mixtureFraction2] = ZFuel2;
    queryPoint[temperature] = T;
    queryPoint[progressVariable] = c;

//    Info << "pre getPSRIndexes" << endl;
    #include "getDefinedPSRIndexesDualFuel.H"
//    Info << "post getPSRIndexes" << endl;

    if(tableIndexesSize == 1)
    {
        // compute index and return exact point location
        label curIndexInTable = getTableFullIndex(ipPrev, itPrev, izPrev1, izPrev2, icPrev);

        scalarField interpolatedData(dataFields.size());
        forAll(interpolatedData, kk)
        {
            interpolatedData[kk] = dataFields[kk][curIndexInTable];
        }

        return interpolatedData;
    }

    #include "calcDefinedPSRWeightsDualFuel.H"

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
            tableIndexes[i][mixtureFraction1],
            tableIndexes[i][mixtureFraction2],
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

Foam::label Foam::definedPSRflameletLibraryDualFuel::getTableFullIndex
(
    label pIndex,
    label tIndex,
    label zIndex1,
    label zIndex2,
    label cIndex
) const
{

    label fullI =   pIndex * (nTIntervals_) * (nZIntervals_1) * (nZIntervals_2) * (cSize_) + tIndex * (nZIntervals_1) * (nZIntervals_2) * (cSize_)  + zIndex1  * (nZIntervals_2) * (cSize_) + zIndex2 * (cSize_) + cIndex;

    return fullI;

}





