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

#include "premixedChemicalEquilibriumflameletLibrary.H"
#include "addToRunTimeSelectionTable.H"
#include "IFstream.H"
#include "SortableList.H"
#include <algorithm>
#include <vector>

#include <numeric>    // std::accumulate
#include <functional> // std::multiplies

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{

    defineTypeNameAndDebug(premixedChemicalEquilibriumflameletLibrary, 0);

    addToRunTimeSelectionTable
    (
        flameletCombustionLibrary,
        premixedChemicalEquilibriumflameletLibrary,
        dictionary
    );

}

const label premixedChemicalEquilibriumflameletLibrary::nDimensions_(5);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::premixedChemicalEquilibriumflameletLibrary::premixedChemicalEquilibriumflameletLibrary
(
    dictionary dict, const Time& T
)
:
    flameletCombustionLibrary(dict, T),

    // Tabulation files
    masterDir_(fileName(dict.lookup("masterDir")).expand()),
    tableName_(dict_.lookup("tableName")),
    libraryPath_(fileName(masterDir_/tableName_)),
    settingsFile_(libraryPath_/"tableProperties"),
    settingsDict_(settingsFile_),
    tableTime_
    (
        Time::controlDictName,
        masterDir_,
        tableName_
    ),

    // Specie
    species_(settingsDict_.lookup("species")),
    outputSpecies_(species_),
    speciesW_(settingsDict_.lookup("speciesW")),
    outputSpeciesW_(speciesW_),

    // Tables of compositions
    tableDataEq_(species_.size()),
    tableDataAdf_(species_.size()),
    speciesToY_(species_.size(), -1),

    c0_
    (
        IOobject
        (
            "c0",
            tableTime_.constant(),
            tableTime_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    cMax_
    (
        IOobject
        (
            "cMax",
            tableTime_.constant(),
            tableTime_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),

    // Pointers
    alphaPtr_
    (
        new volScalarField
        (
            IOobject
            (
                typeName + "::alpha",
                Time_.timeName(),
                Time_.time(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            T.lookupObject<fvMesh>("region0"),
            dimensionedScalar("zero", dimless, 0.0)
        )
    ),
    phiPtr_
    (
        new volScalarField
        (
            IOobject
            (
                typeName + "::phi",
                Time_.timeName(),
                Time_.time(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            T.lookupObject<fvMesh>("region0"),
            dimensionedScalar("zero", dimless, 0.0)
        )
    ),
    ZstPtr_
    (
        new volScalarField
        (
            IOobject
            (
                typeName + "::Zst",
                Time_.timeName(),
                Time_.time(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            T.lookupObject<fvMesh>("region0"),
            dimensionedScalar("zero", dimless, 0.0)
        )
    ),
    egrStarPtr_
    (
        new volScalarField
        (
            IOobject
            (
                typeName + "::egrStar",
                Time_.timeName(),
                Time_.time(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            T.lookupObject<fvMesh>("region0"),
            dimensionedScalar("zero", dimless, 0.0)
        )
    ),

    //The intervals
    egrInterval_(settingsDict_.lookup("egrValues")),
    phiInterval_(settingsDict_.lookup("eqvrValues")),
    tInterval_(settingsDict_.lookup("tValues")),
    pInterval_(settingsDict_.lookup("pValues")),
    cInterval_(settingsDict_.lookup("cValues")),

    pvMin_(min(cInterval_)),
    pvMax_(max(cInterval_)),
    egrMin_(min(egrInterval_)),
    egrMax_(max(egrInterval_)),
    phiMin_(min(phiInterval_)),
    phiMax_(max(phiInterval_)),
    TMin_(min(tInterval_)),
    TMax_(max(tInterval_)),
    pMin_(min(pInterval_)),
    pMax_(max(pInterval_)),

    nEgrIntervals_(egrInterval_.size()),
    nPhiIntervals_(phiInterval_.size()),
    nTIntervals_(tInterval_.size()),
    nPIntervals_(pInterval_.size()),
    nCIntervals_(cInterval_.size()),

    // List of intervals in order (for looping)
    dataIntervals_(5),

    // Stoich AFR, EGR, alpha, phi
    alphaSt_(readScalar(settingsDict_.lookup("alphaSt"))),
    egrFieldName_(dict_.lookupOrDefault<word>("egrFieldName", "transpEGR")),
    
    //Other data
    updatedSpeciesAddressing_(false),
    cThreshold_(readScalar(dict_.lookup("cThreshold"))),
    useChemicalEquilibrium_(dict_.lookupOrDefault("useChemicalEquilibrium", true))
{
    // Intervals
    dataIntervals_.set(tableVariables::progressVariable, cInterval_);
    dataIntervals_.set(tableVariables::egr, egrInterval_);
    dataIntervals_.set(tableVariables::equivalenceRatio, phiInterval_);
    dataIntervals_.set(tableVariables::temperature, tInterval_);
    dataIntervals_.set(tableVariables::pressure, pInterval_);

    // Temperature limits
    if(dict_.found("tMinForLibrary"))
    {
        tMinForLibrary_ = readScalar(dict_.lookup("tMinForLibrary"));
    }
    if(dict_.found("tMaxForLibrary"))
    {
        tMaxForLibrary_ = readScalar(dict_.lookup("tMaxForLibrary"));
    }

    // Read the specie arrays
    for(label ns = 0; ns < species_.size(); ns++)
    {
        word speciesName = species_[ns];

        // Read equilibrium compositions
        tableDataEq_.set
        (
            ns,
            new scalarIOList
            (
                IOobject
                (
                    "Y"+speciesName+"Eq",
                    tableTime_.constant(),
                    tableTime_,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            )
        );

        // Read adf composition
        tableDataAdf_.set
        (
            ns,
            new scalarIOList
            (
                IOobject
                (
                    "Y"+speciesName+"Adf",
                    tableTime_.constant(),
                    tableTime_,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            )
        );
    }

    // Assert that the table has only 2 values in c direction: [0, 1]
    if (cInterval_.size() != 2)
    {
        FatalErrorIn("cValues must be of length 2 with values (0 1). Tabulation only of unburnt and burnt mixture.") << abort(FatalError);
    }
    else if ((pvMin_ != 0.0) or (pvMax_ != 1.0))
    {
        FatalErrorIn("cValues must be of length 2 with values (0 1). Tabulation only of unburnt and burnt mixture.") << abort(FatalError);
    }
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::premixedChemicalEquilibriumflameletLibrary::~premixedChemicalEquilibriumflameletLibrary()
{
    (*alphaPtr_).~volScalarField();
    (*phiPtr_).~volScalarField();
    (*ZstPtr_).~volScalarField();
}

// * * * * * * * * * * * * * * Member functions * * * * * * * * * * * * * * //

void Foam::premixedChemicalEquilibriumflameletLibrary::updateComposition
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
    if(!updatedSpeciesAddressing_)
    {
        createSpeciesToYAddressing(Y);
    }

    // Lookup Tu
    const volScalarField* TbPtr{nullptr};
    bool foundTb = false;
    if (Z.mesh().foundObject<volScalarField>("Tb"))
    {
        TbPtr = &(Z.mesh().lookupObject<volScalarField>("Tb"));
        foundTb = true;
    }
    else
    {
        Info << typeName << " - WARNING: Tb not found in the ObjectRegistry. Cannot use tabulated equilibrium. Using adf instead." << endl;
        TbPtr = &Tu;
    }
    const volScalarField& Tb = *TbPtr;
    TbPtr = nullptr;

    // Update alpha, phi, egrStar, and Zst from Z and Egr
    updateZst(Z);
    volScalarField& alpha_ = *alphaPtr_;
    volScalarField& phi_ = *phiPtr_;
    volScalarField& Zst_ = *ZstPtr_;
    volScalarField& egrStar_ = *egrStarPtr_;
    
    // NOTE: if the mixture is unburnts (C < threshold), 
    // the tabulation at adiabatic flame temperature at Tu 
    // is used for combustion products, otherwise the equilibrium at Tb

    // Update cell values
    forAll(Z, celli)
    {
        bool accessEq = (C[celli] > cThreshold_) & useChemicalEquilibrium_ & foundTb;

        // Clamp input to table boundaries
        scalar ci = min(max(C[celli], 0.), 1.0);
        scalar egri = min(max(egrStar_[celli], egrMin_), egrMax_);
        scalar phii = min(max(phi_[celli], phiMin_), phiMax_);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar Tbi = min(max(accessEq?Tb[celli]:Tu[celli], TMin_), TMax_);
        scalar pi = min(max(p[celli], pMin_), pMax_);

        // Get the index of all input variables
        label ipPrev, ipNext;
        getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

        label icPrev, icNext;
        getClosestIndexes(icPrev, icNext, ci, cInterval_, pvMin_, pvMax_);

        label iphiPrev, iphiNext;
        getClosestIndexes(iphiPrev, iphiNext, phii, phiInterval_, phiMin_, phiMax_);

        label ituPrev, ituNext;
        getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);

        label itbPrev, itbNext;
        getClosestIndexes(itbPrev, itbNext, Tbi, tInterval_, TMin_, TMax_);

        label iegrPrev, iegrNext;
        getClosestIndexes(iegrPrev, iegrNext, egri, egrInterval_, egrMin_, egrMax_);

        // Interpolation
        scalarField interpData = multiLinearInterpolation
        (
            icPrev,
            icNext,
            iegrPrev,
            iegrNext,
            iphiPrev,
            iphiNext,
            itbPrev,
            itbNext,
            ipPrev,
            ipNext,
            pi,
            Tbi,
            phii,
            egri,
            ci,
            accessEq?tableDataEq_:tableDataAdf_
        );

        // Set compositions 
        forAll(Y, i)
        {
            Y[i][celli] = 0.0;
        }

        forAll(speciesToY_, i)
        {
            label curSpeciesIndex = speciesToY_[i];
            Y[curSpeciesIndex][celli] = interpData[i];
            /*if(Y.size() == Youtput.size())
            {
                Youtput[curSpeciesIndex][celli] = interpData[i];
            }*/
        }
        
        if(outputSpecies_.size() == Youtput.size())
        {
            forAll(outputSpecies_, i)
            {
                Youtput[i][celli] = interpData[i];
            }
        }
    }

    // Update boundaries
    forAll(Z.boundaryField(), patchi)
    {
        forAll(Z.boundaryField()[patchi],facei)
        {
            bool accessEq = (C.boundaryField()[patchi][facei] > cThreshold_) & useChemicalEquilibrium_ & foundTb;

            // Clamp input to table boundaries
            scalar ci = min(max(C.boundaryField()[patchi][facei], pvMin_), pvMax_);
            scalar egri = min(max(egrStar_.boundaryField()[patchi][facei], egrMin_), egrMax_);
            scalar phii = min(max(phi_.boundaryField()[patchi][facei], phiMin_), phiMax_);
            scalar Tui = min(max(Tu.boundaryField()[patchi][facei], TMin_), TMax_);
            scalar Tbi = min(max(accessEq?Tb.boundaryField()[patchi][facei]:Tu.boundaryField()[patchi][facei], TMin_), TMax_);
            scalar pi = min(max(p.boundaryField()[patchi][facei], pMin_), pMax_);

            // Get the index of all input variables
            label ipPrev, ipNext;
            getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

            label icPrev, icNext;
            getClosestIndexes(icPrev, icNext, ci, cInterval_, pvMin_, pvMax_);

            label iphiPrev, iphiNext;
            getClosestIndexes(iphiPrev, iphiNext, phii, phiInterval_, phiMin_, phiMax_);

            label ituPrev, ituNext;
            getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);

            label itbPrev, itbNext;
            getClosestIndexes(itbPrev, itbNext, Tbi, tInterval_, TMin_, TMax_);

            label iegrPrev, iegrNext;
            getClosestIndexes(iegrPrev, iegrNext, egri, egrInterval_, egrMin_, egrMax_);
            
            // Interpolation
            scalarField interpData = multiLinearInterpolation
            (
                icPrev,
                icNext,
                iegrPrev,
                iegrNext,
                iphiPrev,
                iphiNext,
                itbPrev,
                itbNext,
                ipPrev,
                ipNext,
                pi,
                Tbi,
                phii,
                egri,
                ci,
                accessEq?tableDataEq_:tableDataAdf_
            );

            // Set compositions 
            forAll(Y, i)
            {
                Y[i].boundaryFieldRef()[patchi][facei] = 0.0;
            }

            forAll(speciesToY_, i)
            {
                label curSpeciesIndex = speciesToY_[i];
                Y[curSpeciesIndex].boundaryFieldRef()[patchi][facei] = interpData[i];
                /*if(Y.size() == Youtput.size())
                {
                    Youtput[curSpeciesIndex].boundaryFieldRef()[patchi][facei] = interpData[i];
                }*/
            }
            
            if(outputSpecies_.size() == Youtput.size())
            {
                forAll(outputSpecies_, i)
                {
                    Youtput[i].boundaryFieldRef()[patchi][facei] = interpData[i];
                }
            }
        }
    }

    forAll(Y, i)
    {
        Y[i].correctBoundaryConditions();
    }
}

// Set to zero (not used)
Foam::volScalarField Foam::premixedChemicalEquilibriumflameletLibrary::pv2Source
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
            typeName + "::pv2s",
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

// Set to zero
Foam::tmp<volScalarField> Foam::premixedChemicalEquilibriumflameletLibrary::pvSource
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
                typeName + "::pvs",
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

Foam::volScalarField Foam::premixedChemicalEquilibriumflameletLibrary::dcdp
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
            typeName + "::dcdp",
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

Foam::tmp<volScalarField> Foam::premixedChemicalEquilibriumflameletLibrary::cMax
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

    // Update alpha, phi, egrStar, and Zst from Z and Egr
    updateZst(Z);
    volScalarField& alpha_ = *alphaPtr_;
    volScalarField& phi_ = *phiPtr_;
    volScalarField& Zst_ = *ZstPtr_;
    volScalarField& egrStar_ = *egrStarPtr_;

    // NOTE: if the mixture is unburnts (C < threshold), 
    // the tabulation at adiabatic flame temperature at Tu 
    // is used for combustion products, otherwise the equilibrium at Tb

    // Update cell values
    forAll(Z, celli)
    {
        // Clamp input to table boundaries
        scalar egri = min(max(egrStar_[celli], egrMin_), egrMax_);
        scalar phii = min(max(phi_[celli], phiMin_), phiMax_);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar pi = min(max(p[celli], pMin_), pMax_);

        // Get the index of all input variables
        label ipPrev, ipNext;
        getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

        label icPrev = 0, icNext = 0; // Both zero

        label iphiPrev, iphiNext;
        getClosestIndexes(iphiPrev, iphiNext, phii, phiInterval_, phiMin_, phiMax_);

        label ituPrev, ituNext;
        getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);

        label iegrPrev, iegrNext;
        getClosestIndexes(iegrPrev, iegrNext, egri, egrInterval_, egrMin_, egrMax_);
        
        // Interpolation
        maxC[celli] = multiLinearInterpolation
            (
                icPrev,
                icNext,
                iegrPrev,
                iegrNext,
                iphiPrev,
                iphiNext,
                ituPrev,
                ituNext,
                ipPrev,
                ipNext,
                pi,
                Tui,
                phii,
                egri,
                0.0,
                cMax_
            );
    }

    // Update boundaries
    forAll(Z.boundaryField(), patchi)
    {
        forAll(Z.boundaryField()[patchi],facei)
        {
            // Clamp input to table boundaries
            scalar egri = min(max(egrStar_.boundaryField()[patchi][facei], egrMin_), egrMax_);
            scalar phii = min(max(phi_.boundaryField()[patchi][facei], phiMin_), phiMax_);
            scalar Tui = min(max(Tu.boundaryField()[patchi][facei], TMin_), TMax_);
            scalar pi = min(max(p.boundaryField()[patchi][facei], pMin_), pMax_);

            // Get the index of all input variables
            label ipPrev, ipNext;
            getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

            label icPrev = 0, icNext = 0; // Both zero

            label iphiPrev, iphiNext;
            getClosestIndexes(iphiPrev, iphiNext, phii, phiInterval_, phiMin_, phiMax_);

            label ituPrev, ituNext;
            getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);

            label iegrPrev, iegrNext;
            getClosestIndexes(iegrPrev, iegrNext, egri, egrInterval_, egrMin_, egrMax_);
            
            // Interpolation
            maxC.boundaryFieldRef()[patchi][facei] = multiLinearInterpolation
            (
                icPrev,
                icNext,
                iegrPrev,
                iegrNext,
                iphiPrev,
                iphiNext,
                ituPrev,
                ituNext,
                ipPrev,
                ipNext,
                pi,
                Tui,
                phii,
                egri,
                0.0,
                cMax_
            );
        }
    }
    maxC.correctBoundaryConditions();

    return tmaxC;
}

Foam::tmp<volScalarField> Foam::premixedChemicalEquilibriumflameletLibrary::c0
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
                "flameletCombustionLibrary::c0",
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
    volScalarField& c0 = tinitC.ref();
    
    // Update alpha, phi, egrStar, and Zst from Z and Egr
    updateZst(Z);
    volScalarField& alpha_ = *alphaPtr_;
    volScalarField& phi_ = *phiPtr_;
    volScalarField& Zst_ = *ZstPtr_;
    volScalarField& egrStar_ = *egrStarPtr_;

    // NOTE: if the mixture is unburnts (C < threshold), 
    // the tabulation at adiabatic flame temperature at Tu 
    // is used for combustion products, otherwise the equilibrium at Tb

    // Update cell values
    forAll(Z, celli)
    {
        // Clamp input to table boundaries
        scalar egri = min(max(egrStar_[celli], egrMin_), egrMax_);
        scalar phii = min(max(phi_[celli], phiMin_), phiMax_);
        scalar Tui = min(max(Tu[celli], TMin_), TMax_);
        scalar pi = min(max(p[celli], pMin_), pMax_);

        // Get the index of all input variables
        label ipPrev, ipNext;
        getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

        label icPrev = 0, icNext = 0; // Both zero

        label iphiPrev, iphiNext;
        getClosestIndexes(iphiPrev, iphiNext, phii, phiInterval_, phiMin_, phiMax_);

        label ituPrev, ituNext;
        getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);

        label iegrPrev, iegrNext;
        getClosestIndexes(iegrPrev, iegrNext, egri, egrInterval_, egrMin_, egrMax_);
        
        // Interpolation
        c0[celli] = multiLinearInterpolation
            (
                icPrev,
                icNext,
                iegrPrev,
                iegrNext,
                iphiPrev,
                iphiNext,
                ituPrev,
                ituNext,
                ipPrev,
                ipNext,
                pi,
                Tui,
                phii,
                egri,
                0,
                c0_
            );
    }

    // Update boundaries
    forAll(Z.boundaryField(), patchi)
    {
        forAll(Z.boundaryField()[patchi],facei)
        {
            // Clamp input to table boundaries
            scalar egri = min(max(egrStar_.boundaryField()[patchi][facei], egrMin_), egrMax_);
            scalar phii = min(max(phi_.boundaryField()[patchi][facei], phiMin_), phiMax_);
            scalar Tui = min(max(Tu.boundaryField()[patchi][facei], TMin_), TMax_);
            scalar pi = min(max(p.boundaryField()[patchi][facei], pMin_), pMax_);

            // Get the index of all input variables
            label ipPrev, ipNext;
            getClosestIndexes(ipPrev, ipNext, pi, pInterval_, pMin_, pMax_);

            label icPrev = 0, icNext = 0; // Both zero

            label iphiPrev, iphiNext;
            getClosestIndexes(iphiPrev, iphiNext, phii, phiInterval_, phiMin_, phiMax_);

            label ituPrev, ituNext;
            getClosestIndexes(ituPrev, ituNext, Tui, tInterval_, TMin_, TMax_);

            label iegrPrev, iegrNext;
            getClosestIndexes(iegrPrev, iegrNext, egri, egrInterval_, egrMin_, egrMax_);
            
            // Interpolation
            c0.boundaryFieldRef()[patchi][facei] = multiLinearInterpolation
            (
                icPrev,
                icNext,
                iegrPrev,
                iegrNext,
                iphiPrev,
                iphiNext,
                ituPrev,
                ituNext,
                ipPrev,
                ipNext,
                pi,
                Tui,
                phii,
                egri,
                0,
                c0_
            );
        }
    }
    c0.correctBoundaryConditions();

    return tinitC;
}

Foam::volScalarField Foam::premixedChemicalEquilibriumflameletLibrary::ignDly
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
    FatalErrorIn("Ignition delay not tabulated.") << abort(FatalError);
}

Foam::volScalarField Foam::premixedChemicalEquilibriumflameletLibrary::dlyFunc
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
    FatalErrorIn("Ignition delay not tabulated.") << abort(FatalError);
}

const std::tuple<Foam::scalarList,Foam::List<Foam::labelList>> Foam::premixedChemicalEquilibriumflameletLibrary::computeWeightsAndNodes
(
    const labelList& lowerLims,
    const labelList& higherLims,
    const scalarList& queryPoint
) const
{
    // The computation is performed as follows:
    // 1) splitting the space in 2^n sub-volumens, where n is the number of input coordinates
    // 2) The weith of each node is given by the volume of the opposit diagonal sub-volume devided by the total volume
    // 3) Weighted interpolation of node values

    // With binary representation of index, where (0:lower) and (1:higher):
    //      W(0,...,0,0,0) = (p_{0} - x_{0,min})*...*(p_{n-1} - x_{n-1,min})*(p_{n} - x_{n,min})/prod_{i}(x_{i,max} - x_{i,min})
    //      W(0,...,0,0,1) = (p_{0} - x_{0,min})*...*(p_{n-1} - x_{n-1,min})*(x_{n,max} - p_{n})/prod_{i}(x_{i,max} - x_{i,min})
    //      W(0,...,0,1,0) = (p_{0} - x_{0,min})*...*(x_{n-1,max} - p_{n-1})*(x_{n,max} - p_{n})/prod_{i}(x_{i,max} - x_{i,min})
    //      ... 
    //      W(1,...,1,1,1) = (x_{0,max} - p_{0})*...*(x_{n-1,max} - p_{n-1})*(x_{n,max} - p_{n})/prod_{i}(x_{i,max} - x_{i,min})
    //
    //      W_ii = W((ii)_2) = w_0 * w_1 * ... * w_ii for ii = {0..(2^n - 1)}
    
    // Normalize the query point to convert into a unit-volume domain
    scalarList normQueryPoint(nDimensions_, 0.0);
    scalarList conjNormQueryPoint(nDimensions_, 0.0); // The conjugate (1. - normQueryPoint)

    // Compute total volume and active dimensions
    labelList activeDimensions(nDimensions_, 0);    //Using int as bool
    labelList dimensionBound(nDimensions_,-1); // if query-point is close enough to one of the limits, project on that limit [reduce dimensionality]
    for (int jj = 0; jj < nDimensions_; jj++)
    {
        // Skip dipension if it has 1-length
        if (higherLims[jj] != lowerLims[jj])
        {
            // Normalize
            normQueryPoint[jj] = (queryPoint[jj] - dataIntervals_[jj][lowerLims[jj]])/(dataIntervals_[jj][higherLims[jj]] - dataIntervals_[jj][lowerLims[jj]]);
            conjNormQueryPoint[jj] = 1. - normQueryPoint[jj];
            
            // Check if the query-point collapses on one boundary
            if (normQueryPoint[jj] < SMALL)
            {
                // Bound to lower limit
                dimensionBound[jj] = lowerLims[jj];
            }
            else if ((1. - normQueryPoint[jj]) < SMALL)
            {
                // Bound to higher higher
                dimensionBound[jj] = higherLims[jj];
            }
            else
            {
                // This dimension is active
                activeDimensions[jj] = 1;
            }
        }
        else
        {
            dimensionBound[jj] = lowerLims[jj]; // Bound to lower limit
        }
    }

    // Compute the weights of active nodes
    scalarList weights(pow(2, sum(activeDimensions)), 1.0);
    List<labelList> nodes(pow(2, sum(activeDimensions)), labelList(nDimensions_, -1));
    
    // Check for the special case where no active dimension is found
    if (sum(activeDimensions) == 0)
    {
        for (int jj = 0; jj < nDimensions_; jj++)
        {
            //Clamp
            nodes[0][jj] = dimensionBound[jj];
        }
        return std::tuple<Foam::scalarList,Foam::List<Foam::labelList>>{weights, nodes};
    }

    //NOTE: Potential for optimization
    // Note that the computation of two similar nodes can be optmized
    //      W(0,0,1,0,1,1) = w_0,0 * w_0,1 * ... * w_1,ii 
    //      W(1,0,1,0,1,1) = w_1,0 * w_0,1 * ... * w_1,ii 
    //
    //      Defining:
    //      ww(0,1,0,1,1) = w_1,0 * ... * w_1,ii 
    //      W(0,0,1,0,1,1) = w_0,0 * ww(1,0,1,1)
    //      W(1,0,1,0,1,1) = w_1,0 * ww(1,0,1,1)
    //
    // So the computation can be optimized by storing the value of ww(1,0,1,1) in a lookup table and
    // using it to compute all the later nodes that share the trailing 4 digits of the binary representation
    //
    // NOTE: this optimization makes sense only if there are at least 3 active dimensions

    if (sum(activeDimensions) > 2)
    {
        //0 0 0 0 0 = 0
        //0 0 0 0 1 = 1
        //0 0 0 1 0 = 2
        //0 0 0 1 1 = 3
        //0 0 1 0 0 = 4
        //0 0 1 0 1 = 5
        //0 0 1 1 0 = 6
        //0 0 1 1 1 = 7
        //0 1 0 0 0 = 8
        //0 1 0 0 1 = 9
        //0 1 0 1 0 = 10
        //0 1 0 1 1 = 11
        //0 1 1 0 0 = 12
        //0 1 1 0 1 = 13
        //0 1 1 1 0 = 14
        //0 1 1 1 1 = 15

        // 0 = 00000 -> table[0] = [w[0], w[0,0], w[0,0,0] ...]
        // 1 = 00001 -> table[1] = [w[1], w[0,1], w[0,0,1] ...]

        // Switching to notation:
        //      w[binaryNumber] = w(<decimalNumber>,<totalBinaryDigits>)

        // 0 = 00000 -> table[0] = [w(0,1), w(0,2), w(0,3) ...]
        // 1 = 00001 -> table[1] = [w(1,1), w(1,2), w(1,3) ...]

        // index = 8 = 00100 = 2^3 + 0
        // weight = w_0,0 * w_0,1 * w[0,0]
        // 8 = 00100 -> table[8] = [-1, -1, w(8,3), w(8,4), w(8,5) ...]
        
        // index = 11 = 00111 = 2^3 + 3
        // weight = w_0,0 * w_0,1 * w[1,1]
        // 11 = 00111 -> table[11] = [-1, -1, w(11,3), w(11,4), w(11,5) ...]

        // index = ii = 2^k + jj
        // weight = w_0,0 * w_0,1 * w(jj,k) = w_0,0 * w_0,1 * table[jj][k-1]
        // 11 = 00111 -> table[ii] = [-1, -1, ..., w(ii,k), w(ii,k+1), w(ii,k), ...]
    }

    // Loop over sub-volumes
    for (int ii = 0; ii < pow(2, sum(activeDimensions)); ii++)
    {
        // Create variable with which looping in binary representation
        int binaryIndex{ii};

        // The node to which access
        labelList node(nDimensions_, -1);

        // Loop over number of dimensions for the product-loop
        for (int jj = 0; jj < nDimensions_; jj++)
        {
            // Skip non-active dimensions
            if (activeDimensions[jj])
            {
                // number has last digit equal to 1 in binary representation if it is odd
                weights[ii] *= ((binaryIndex % 2) == 1)
                ?
                normQueryPoint[jj]
                :
                conjNormQueryPoint[jj];
                
                // Node entry
                nodes[ii][jj] = ((binaryIndex % 2) == 1) ? higherLims[jj] : lowerLims[jj];

                // Bit shift to switch to next bit in the binary representation of binaryIndex
                // 1101 -> 0110
                binaryIndex = binaryIndex >> 1;
            }
            else
            {
                //Clamp
                nodes[ii][jj] = dimensionBound[jj];
            }
        }
    }
    return std::tuple<Foam::scalarList,Foam::List<Foam::labelList>>{weights, nodes};
}

Foam::scalar Foam::premixedChemicalEquilibriumflameletLibrary::multiLinearInterpolation
(
    label icPrev,
    label icNext,
    label iegrPrev,
    label iegrNext,
    label iphiPrev,
    label iphiNext,
    label itPrev,
    label itNext,
    label ipPrev,
    label ipNext,
    scalar p,
    scalar T,
    scalar phi,
    scalar egr,
    scalar c,
    const scalarIOList& dataField
) const
{
    scalarList queryPoint(nDimensions_, 0.0);
    queryPoint[tableVariables::pressure] = p;
    queryPoint[tableVariables::temperature] = T;
    queryPoint[tableVariables::equivalenceRatio] = phi;
    queryPoint[tableVariables::egr] = egr;
    queryPoint[tableVariables::progressVariable] = c;

    // Construct table of index for interpolation
    labelList lowerLimits(nDimensions_, -1);
    labelList higherLimits(nDimensions_, -1);
    {
        lowerLimits[tableVariables::pressure] = ipPrev;
        higherLimits[tableVariables::pressure] = ipNext;
        lowerLimits[tableVariables::temperature] = itPrev;
        higherLimits[tableVariables::temperature] = itNext;
        lowerLimits[tableVariables::equivalenceRatio] = iphiPrev;
        higherLimits[tableVariables::equivalenceRatio] = iphiNext;
        lowerLimits[tableVariables::egr] = iegrPrev;
        higherLimits[tableVariables::egr] = iegrNext;
        lowerLimits[tableVariables::progressVariable] = icPrev;
        higherLimits[tableVariables::progressVariable] = icNext;
    }

    // Compute weights and nodes
    std::tuple<Foam::scalarList,Foam::List<Foam::labelList>> WN{computeWeightsAndNodes(lowerLimits, higherLimits, queryPoint)};
    const Foam::scalarList& weights{std::get<0>(WN)};
    const Foam::List<Foam::labelList>& nodes{std::get<1>(WN)};

    // Interpolate
    scalar returnValue{0.0};
    forAll(weights, ii)
    {
        returnValue += weights[ii]*dataField[getTableFullIndex(nodes[ii])];
    }
    return returnValue;
}

Foam::scalarField Foam::premixedChemicalEquilibriumflameletLibrary::multiLinearInterpolation
(
    label icPrev,
    label icNext,
    label iegrPrev,
    label iegrNext,
    label iphiPrev,
    label iphiNext,
    label itPrev,
    label itNext,
    label ipPrev,
    label ipNext,
    scalar p,
    scalar T,
    scalar phi,
    scalar egr,
    scalar c,
    const PtrList<scalarIOList>& dataFields
) const
{
    scalarList queryPoint(nDimensions_, 0.0);
    queryPoint[tableVariables::pressure] = p;
    queryPoint[tableVariables::temperature] = T;
    queryPoint[tableVariables::equivalenceRatio] = phi;
    queryPoint[tableVariables::egr] = egr;
    queryPoint[tableVariables::progressVariable] = c;

    // Construct table of index for interpolation
    labelList lowerLimits(nDimensions_, -1);
    labelList higherLimits(nDimensions_, -1);
    {
        lowerLimits[tableVariables::pressure] = ipPrev;
        higherLimits[tableVariables::pressure] = ipNext;
        lowerLimits[tableVariables::temperature] = itPrev;
        higherLimits[tableVariables::temperature] = itNext;
        lowerLimits[tableVariables::equivalenceRatio] = iphiPrev;
        higherLimits[tableVariables::equivalenceRatio] = iphiNext;
        lowerLimits[tableVariables::egr] = iegrPrev;
        higherLimits[tableVariables::egr] = iegrNext;
        lowerLimits[tableVariables::progressVariable] = icPrev;
        higherLimits[tableVariables::progressVariable] = icNext;
    }

    // Compute weights and nodes ONLY ONCE
    std::tuple<Foam::scalarList,Foam::List<Foam::labelList>> WN{computeWeightsAndNodes(lowerLimits, higherLimits, queryPoint)};
    const Foam::scalarList& weights{std::get<0>(WN)};
    const Foam::List<Foam::labelList>& nodes{std::get<1>(WN)};

    // Interpolate all variables
    scalarField results(dataFields.size(), 0.0);
    forAll(dataFields, ii)
    {
        // Interpolate
        forAll(weights, jj)
        {
            results[ii] += weights[jj]*dataFields[ii][getTableFullIndex(nodes[jj])];
        }
    }
    return results;
}

void Foam::premixedChemicalEquilibriumflameletLibrary::createSpeciesToYAddressing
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

void Foam::premixedChemicalEquilibriumflameletLibrary::updateZst
(
    const volScalarField& Z
) const
{
    // lookup EGR 
    const volScalarField& egr = Z.mesh().lookupObject<volScalarField>(egrFieldName_);

    volScalarField& alpha_ = *alphaPtr_;
    volScalarField& phi_ = *phiPtr_;
    volScalarField& Zst_ = *ZstPtr_;
    volScalarField& egrStar_ = *egrStarPtr_;

    // Compute alpha and phi from Z and EGR
    alpha_ = ::max((dimensionedScalar("one", dimless, 1.0) - egr)/::max(Z, SMALL) - dimensionedScalar("one", dimless, 1.0), SMALL);
    phi_ = alphaSt_/alpha_;

    // Compute egrStar defined as (m_egr/(m_air + m_egr))
    egrStar_ = ::min(::max(egr/::max((dimensionedScalar("one", dimless, 1.0) - Z), SMALL), 0.0), 1.0);

    // Compute stoichiometric mixture fraction
    Zst_ = (dimensionedScalar("one", dimless, 1.0) - egr)/(dimensionedScalar("one", dimless, 1.0) + alphaSt_);
}


