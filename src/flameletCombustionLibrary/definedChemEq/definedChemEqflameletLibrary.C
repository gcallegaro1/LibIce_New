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

#include "definedChemEqflameletLibrary.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "IFstream.H"
#include "SortableList.H"
#include <algorithm>
#include <vector>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

    defineTypeNameAndDebug(definedChemEqflameletLibrary, 0);

    addToRunTimeSelectionTable
    (
        flameletCombustionLibrary,
        definedChemEqflameletLibrary,
        dictionary
    );

}

const label definedChemEqflameletLibrary::nDimensions_(4);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::definedChemEqflameletLibrary::definedChemEqflameletLibrary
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
    assumeMixingLine_(false),
    TFuelMixingLine_(settingsDict_.lookupOrDefault("TFuelMixingLine", 300)),

    rhoInPvSource_(settingsDict_.lookupOrDefault("rhoInPvSource", false)),

    species_(settingsDict_.lookup("species")),
    outputSpecies_(species_),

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

    tableDataEq_(species_.size()),
    tableDataAdf_(species_.size()),

    c0_
    (
        IOobject
        (
            "c0",
            PSRTime_.constant(),
            PSRTime_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),

    cMax_
    (
        IOobject
        (
            "cMax",
            PSRTime_.constant(),
            PSRTime_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),

    dataIntervals_(4),

    //logTime_(libraryDict_.lookup("logTime")),
    //logTemperature_(libraryDict_.lookup("logTemperature")),
    //minCForCDot_(readScalar(libraryDict_.lookup("minCForCDot"))),
    //pvSourceFromTime_(libraryDict_.lookup("pvSourceFromTime")),
    //useNormalizedC_(false),

    //limitIgnitionRange_(false),
    //limitPVSourceWithDelay_(false),

    //minZIgnitionRange_(ZMinForLibrary_),
    //maxZIgnitionRange_(ZMaxForLibrary_),
    //minCOutOfIgnitionRange_(0.0),

    speciesW_(settingsDict_.lookup("speciesW")),
    outputSpeciesW_(speciesW_),
    updatedSpeciesAddressing_(false),
    speciesToY_(species_.size(), -1),
    cThreshold_(readScalar(libraryDict_.lookup("cThreshold")))

    //ATOL_(readScalar(libraryDict_.lookup("ATOL"))),

    //limitRRInPhiRange_(libraryDict_.lookupOrDefault("limitRRInPhiRange", false))
{

    //if(libraryDict_.found("useNormalizedC"))
    //{
    //    useNormalizedC_ = Switch(libraryDict_.lookup("useNormalizedC"));
    //}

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

    //ZMinForRange_ = ZMinForLibrary_;
    //ZMaxForRange_ = ZMaxForLibrary_;

    /*
    if(limitRRInPhiRange_)
    {
        scalar equivMaxForRange(readScalar(libraryDict_.lookup("equivMaxForRange")));
        scalar equivMinForRange(readScalar(libraryDict_.lookup("equivMinForRange")));

        ZMinForRange_ =  equivMinForRange/(equivMinForRange - 1.0 + 1.0/stoichiometricMixtureFraction_);
        ZMaxForRange_ =  equivMaxForRange/(equivMaxForRange - 1.0 + 1.0/stoichiometricMixtureFraction_);

    }
    */

    Info << "ZMaxForLibrary = " << ZMaxForLibrary_ << ", ZMinForLibrary = " << ZMinForLibrary_ << endl;

    if(libraryDict_.found("tabulateEnthalpy"))
    {
        tabulateEnthalpy_ = Switch(libraryDict_.lookup("tabulateEnthalpy"));
    }

    /*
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
    */

    /*
    if(libraryDict_.found("maxZIgnitionRange"))
    {
        maxZIgnitionRange_ = readScalar(libraryDict_.lookup("maxZIgnitionRange"));
    }

    if(libraryDict_.found("minCOutOfIgnitionRange"))
    {
        minCOutOfIgnitionRange_ = readScalar(libraryDict_.lookup("minCOutOfIgnitionRange"));
    }
    */

    Info << "ZMinForLibrary is " << ZMinForLibrary_ << endl;

    label nSpecies = species_.size();

    for(label ns = 0; ns < nSpecies; ns++)
    {
        word speciesName = species_[ns];

        tableDataEq_.set
        (
            ns,
            new scalarIOList
            (
                IOobject
                (
                    "Y"+speciesName+"Eq",
                    PSRTime_.constant(),
                    PSRTime_,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            )
        );
    }

    for(label ns = 0; ns < nSpecies; ns++)
    {
        word speciesName = species_[ns];

        tableDataAdf_.set
        (
            ns,
            new scalarIOList
            (
                IOobject
                (
                    "Y"+speciesName+"Adf",
                    PSRTime_.constant(),
                    PSRTime_,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            )
        );
    }

    dataIntervals_.set(0, cInterval_);
    dataIntervals_.set(1, zInterval_);
    dataIntervals_.set(2, tInterval_);
    dataIntervals_.set(3, pInterval_);

    Info << "TABLE Adf DATA SIZE = " << tableDataAdf_.size() << endl;
    Info << "TABLE Eq DATA SIZE = " << tableDataEq_.size() << endl;


}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::definedChemEqflameletLibrary::~definedChemEqflameletLibrary()
{}

// * * * * * * * * * * * * * * Member functions * * * * * * * * * * * * * * //

void Foam::definedChemEqflameletLibrary::updateComposition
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

    //scalar cThres = .99;

    if(!updatedSpeciesAddressing_)
    {
        createSpeciesToYAddressing(Y);
    }

    bool burned = false;

    if(max(C).value() > 0.5)
    {
        burned = true;
    }

    volScalarField Tquery = Tu;

    if(burned)
    {

        Info << "BURNED" << endl;

        const volScalarField& Tb =
        const_cast<const volScalarField&>
        (
            Z.mesh().lookupObject<volScalarField>("Tb")
        );

        Tquery = Tb;
    }

    const volScalarField& normalizedC =
    const_cast<const volScalarField&>
    (
        Z.mesh().lookupObject<volScalarField>("normalizedC")
    );


    forAll(Z, celli)
    {

        scalar ci = min(max(C[celli], 0), 1.0);
        scalar zi = min(max(Z[celli], ZMin_), ZMax_);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar pi = min(max(p[celli], pMin_), pMax_);

        scalar Tqi = min(max(Tquery[celli], TMin_), TMax_);

        label ipPrev, ipNext;
        getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

        label icPrev, icNext;
        getClosestIndexes(icPrev, icNext, ci, cInterval_, 0, 1);

        label izPrev, izNext;
        getClosestIndexes(izPrev, izNext, zi, zInterval_, ZMin_, ZMax_);

        label ituPrev, ituNext;
        getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);

        label itqPrev, itqNext;
        getClosestIndexes(itqPrev, itqNext, Tqi, tInterval_, TMin_, TMax_);

        scalarField interpData0 = multiLinearInterpolation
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
            0,
            tableDataAdf_
        );

        scalarField interpData1 = multiLinearInterpolation
        (
            icPrev,
            icNext,
            izPrev,
            izNext,
            (normalizedC[celli]>cThreshold_)?itqPrev:ituPrev,
            (normalizedC[celli]>cThreshold_)?itqNext:ituNext,
            ipPrev,
            ipNext,
            pi,
            //Tui,
            (normalizedC[celli]>cThreshold_)?Tqi:Tui,
            zi,
            1,
            (normalizedC[celli]>cThreshold_)?tableDataEq_:tableDataAdf_
        );

        scalarField interpData = (1.0 - ci)*interpData0 + ci*interpData1;

        forAll(Y, i)
        {
            Y[i][celli] = 0.0;
        }

        forAll(speciesToY_, i)
        {
            label curSpeciesIndex = speciesToY_[i];
            Y[curSpeciesIndex][celli] = interpData[i];
            if(Y.size() == Youtput.size())
            {
                Youtput[curSpeciesIndex][celli] = interpData[i];
            }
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
            scalar zi = min(max(Z.boundaryField()[patchi][facei], ZMin_), ZMax_);
            scalar Tui = min(max(Tu.boundaryField()[patchi][facei], TMin_), TMax_);
            scalar Tqi = min(max(Tquery.boundaryField()[patchi][facei], TMin_), TMax_);


            scalar pi = min(max(p.boundaryField()[patchi][facei], pMin_), pMax_);

            label ipPrev, ipNext;
            getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

            label icPrev, icNext;
            getClosestIndexes(icPrev, icNext, ci, cInterval_, 0, 1);

            label izPrev, izNext;
            getClosestIndexes(izPrev, izNext, zi, zInterval_, ZMin_, ZMax_);

            label ituPrev, ituNext;
            getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);

            label itqPrev, itqNext;
            getClosestIndexes(itqPrev, itqNext, Tqi, tInterval_, TMin_, TMax_);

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
                (normalizedC.boundaryField()[patchi][facei]>cThres)?Tqi:Tui,
                zi,
                ci,
                (normalizedC.boundaryField()[patchi][facei]>cThres)?tableDataEq_:tableDataAdf_
            );
            */

            scalarField interpData0 = multiLinearInterpolation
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
                0,
                tableDataAdf_
            );

            scalarField interpData1 = multiLinearInterpolation
            (
                icPrev,
                icNext,
                izPrev,
                izNext,
                (normalizedC.boundaryField()[patchi][facei]>cThreshold_)?itqPrev:ituPrev,
                (normalizedC.boundaryField()[patchi][facei]>cThreshold_)?itqNext:ituNext,
                ipPrev,
                ipNext,
                pi,
                //Tui,
                (normalizedC.boundaryField()[patchi][facei]>cThreshold_)?Tqi:Tui,
                zi,
                1,
                (normalizedC.boundaryField()[patchi][facei]>cThreshold_)?tableDataEq_:tableDataAdf_
            );

            scalarField interpData = (1.0 - ci)*interpData0 + ci*interpData1;

            forAll(speciesToY_, i)
            {
                label curSpeciesIndex = speciesToY_[i];
                bY[curSpeciesIndex][patchi][facei] = interpData[i];
                if(Y.size() == Youtput.size())
                {
                    bYOutput[curSpeciesIndex][patchi][facei] = interpData[i];
                }
            }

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

Foam::volScalarField Foam::definedChemEqflameletLibrary::pv2Source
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
            "definedChemEqflameletLibrary::pv2s",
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

Foam::tmp<volScalarField> Foam::definedChemEqflameletLibrary::pvSource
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
                "definedChemEqflameletLibrary::pvs",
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

    return tpvDot;

}


Foam::volScalarField Foam::definedChemEqflameletLibrary::dcdp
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
            "definedChemEqflameletLibrary::dcdp",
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



Foam::tmp<volScalarField> Foam::definedChemEqflameletLibrary::cMax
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

        getClosestIndexes(icPrev, icNext, max(pv1, 0), cInterval_, 0, 1);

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
            cMax_ // modified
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


            getClosestIndexes(icPrev, icNext, max(pv1, 0), cInterval_, 0, 1);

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
                cMax_ // modified
            );

        }

    }

    maxC.correctBoundaryConditions();

    return tmaxC;

}


Foam::tmp<volScalarField> Foam::definedChemEqflameletLibrary::c0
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
    tmp<volScalarField> tinitC
    (
        new volScalarField
        (
            IOobject
            (
                "definedChemEqflameletLibrary::initC",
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

        getClosestIndexes(icPrev, icNext, max(pv1, 0), cInterval_, 0, 1);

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
            pi,
            Tui,
            zi,
            pv0,
            c0_ // modified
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

            getClosestIndexes(icPrev, icNext, max(pv1, 0), cInterval_, 0, 1);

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
                pi,
                Tui,
                zi,
                pv0,
                c0_ // modified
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




Foam::volScalarField Foam::definedChemEqflameletLibrary::ignDly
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
            "definedChemEqflameletLibrary::tauDelay",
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


    tauDelay.correctBoundaryConditions();

    //Info << "tauDelay max = " << max(tauDelay).value() << ", tauDelay min = " << min(tauDelay).value() << endl;

    return tauDelay;
}





Foam::volScalarField Foam::definedChemEqflameletLibrary::dlyFunc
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
            "definedChemEqflameletLibrary::delayI",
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


    delayI.correctBoundaryConditions();

    return delayI;
}



Foam::scalar Foam::definedChemEqflameletLibrary::interpolateCDot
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

    //#include "getDefinedPSRIndexes.H"
    #include "getDefinedChemEqIndexes.H"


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

Foam::scalar Foam::definedChemEqflameletLibrary::multiLinearInterpolation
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

    //#include "getDefinedPSRIndexesPVSource.H"
    #include "getDefinedChemEqIndexesPVSource.H"

    if(tableIndexesSize == 1)
    {
        label curIndexInTable = getTableFullIndex(ipPrev, itPrev, izPrev, icPrev);
        return dataField[curIndexInTable];
    }

    //#include "calcDefinedPSRWeightsPVSource.H"
    #include "calcDefinedChemEqWeightsPVSource.H"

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

Foam::scalarField Foam::definedChemEqflameletLibrary::multiLinearInterpolation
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

    //#include "getDefinedPSRIndexes.H"
    #include "getDefinedChemEqIndexes.H"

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

    //#include "calcDefinedPSRWeights.H"
    #include "calcDefinedChemEqWeights.H"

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
Foam::label Foam::definedChemEqflameletLibrary::getTableFullIndex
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

void Foam::definedChemEqflameletLibrary::createSpeciesToYAddressing
(
    const PtrList<volScalarField>& Y
) const
{

    boolList foundSpecies(species_.size(), false);

    forAll(species_, ns)
    {
        forAll(Y, i)
        {
            if(species_[ns] == Y[i].name())
            {
                Info << "Found species " << species_[ns] << endl;
                foundSpecies[ns] = true;
                speciesToY_[ns] = i;
            }
        }
    }

    forAll(foundSpecies, ns)
    {
        if(!foundSpecies[ns])
        {
            FatalErrorIn("Cannot find species ") << species_[ns] << " in composition" << abort(FatalError);
        }
    }

    updatedSpeciesAddressing_ = true;

}


