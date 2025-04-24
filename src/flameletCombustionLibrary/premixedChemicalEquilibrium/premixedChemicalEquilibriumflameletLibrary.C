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
#include "zeroGradientFvPatchFields.H"
#include "fixedValueFvPatchFields.H"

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

    const word premixedChemicalEquilibriumflameletLibrary::c0Name_ = "c0";
    const word premixedChemicalEquilibriumflameletLibrary::cMaxName_ = "cMax";

    const wordList premixedChemicalEquilibriumflameletLibrary::variables_ = wordList
    {
        "p", "t", "eqvr", "egr", "c"
    };
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::premixedChemicalEquilibriumflameletLibrary::premixedChemicalEquilibriumflameletLibrary
(
    dictionary dict, const Time& T
)
:
    flameletCombustionLibrary(dict, T),
    phiEgrBasedFlamelet(dict, T),
    tabulation(dict, false), // Do not read the table yet (backward compatibility)
    updatedSpeciesAddressing_(false)
{
    // Read data from tableProperties
    species_ = tableProperties().lookup<wordList>("species");
    speciesW_ = tableProperties().lookup<scalarList>("speciesW");
    speciesToY_ = labelList(species_.size(), -1);

    // Construct the names of the fields
    for(label ns = 0; ns < species_.size(); ns++)
    {
        word speciesName = species_[ns];

        tableFieldsEq_.append("Y"+speciesName+"Eq");
        tableFieldsAdf_.append("Y"+speciesName+"Adf");
    }

    // Backward compatibility: If inputVariables is not found, overwrite it with the variables_ static member
    if (!tableProperties().found("inputVariables"))
    {
        //Input variables
        tableProperties().set("inputVariables", variables_);
    }
    // Backward compatibility: If output fields is not found, overwrite it with what is expected
    if (!tableProperties().found("fields"))
    {
        wordList fields = tableFieldsAdf_;
        fields.append(tableFieldsEq_);
        fields.append(c0Name_);
        fields.append(cMaxName_);
        tableProperties().set("fields",fields);
    }
    
    // Load the tabulation
    readTableProperties();
    readFields();

    //Other data
    alphaSt_ = tableProperties().lookup<scalar>("alphaSt");

    Info << "Species: " << species_ << endl;
    Info << "Species molar mass: " << speciesW_ << endl;
    Info << "AlphaSt: " << alphaSt_ << endl;

    // Data from dictionary
    cThreshold_ = dict_.lookup<scalar>("cThreshold");
    useChemicalEquilibrium_ = dict_.lookupOrDefault("useChemicalEquilibrium", true);
    Info << "Use chemical equilibrium: " << useChemicalEquilibrium_ << endl;
    Info << "Threshold for c: " << cThreshold_ << endl;

    // ************ Sanity checks ************ //

    // Check consistency of input variables
    if (variables() != premixedChemicalEquilibriumflameletLibrary::variables_)
    {
        FatalErrorIn(typeName + "::" + typeName) << "The input variables of the table must be " << premixedChemicalEquilibriumflameletLibrary::variables_ << " (" << variables() << " was found)" << abort(FatalError);
    }

    // Assert that the table has only 2 values in c direction: [0, 1]
    if (cInterval() != scalarField(scalarList{0, 1}))
    {
        FatalErrorIn("premixedChemicalEquilibriumflameletLibrary::premixedChemicalEquilibriumflameletLibrary")
        << "cValues must be of length 2 with values (0 1). Tabulation only of unburnt and burnt mixture." 
        << " (" << cInterval() << " was found)"
        << abort(FatalError);
    }

    // Check consistency of output fields
    wordList fields = tableFieldsAdf_;
    fields.append(tableFieldsEq_);
    fields.append(c0Name_);
    fields.append(cMaxName_);
    forAllConstIter(wordList, fields, field)
    {
        if (!data().found(*field))
        {
            FatalErrorIn(typeName + "::" + typeName) << "Field " << *field << " not found in the table." << abort(FatalError);
        }
    }
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::premixedChemicalEquilibriumflameletLibrary::~premixedChemicalEquilibriumflameletLibrary()
{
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

    // Update alpha, phi, egrStar, and Zst from Z and Egr
    updateZst(Z);

    // Lookup Tu
    bool foundTb_ = false;
    autoPtr<const volScalarField> Tb_{nullptr};
    if (Z.mesh().foundObject<volScalarField>("Tb"))
    {
        foundTb_ = true;
        Tb_ = &(Z.mesh().lookupObject<volScalarField>("Tb"));
    }
    else
    {
        Tb_ = nullptr;
        Info << typeName << " - WARNING: Tb not found in the ObjectRegistry. Cannot use tabulated equilibrium. Using adf instead." << endl;
    }

    // NOTE: if the mixture is unburnts (C < threshold), 
    // the tabulation at adiabatic flame temperature at Tu 
    // is used for combustion products, otherwise the equilibrium at Tb

    // Update cell values
    forAll(Z, celli)
    {
        bool accessEq = (C[celli] > cThreshold_) & useChemicalEquilibrium_ & foundTb_;
        
        const wordList& fields = accessEq?tableFieldsEq_:tableFieldsAdf_;
        const scalarList interpData = interpolate
        (
            scalarList
            {
                p[celli], 
                !accessEq?Tu[celli]:Tb_()[celli],  // In this order because Tb_ might refer to nullptr if foundTb_ is false
                phi()[celli], 
                egrStar()[celli], 
                C[celli]
            },
            fields
        );

        forAll(speciesToY_, i)
        {
            label curSpeciesIndex = speciesToY_[i];
            Y[curSpeciesIndex][celli] = interpData[i];
            /*if(Y.size() == Youtput.size())
            {
                Youtput[curSpeciesIndex][celli] = interpData[i];
            }*/
        }
        
        if(outputSpecies().size() == Youtput.size())
        {
            forAll(outputSpecies(), i)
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
            bool accessEq = (C.boundaryField()[patchi][facei] > cThreshold_) & useChemicalEquilibrium_ & foundTb_;

            const wordList& fields = accessEq?tableFieldsEq_:tableFieldsAdf_;
            const scalarList interpData = interpolate
            (
                scalarList
                {
                    p.boundaryField()[patchi][facei], 
                    !accessEq?Tu.boundaryField()[patchi][facei]:Tb_().boundaryField()[patchi][facei],  // In this order because Tb_ might refer to nullptr if foundTb_ is false
                    phi().boundaryField()[patchi][facei], 
                    egrStar().boundaryField()[patchi][facei], 
                    C.boundaryField()[patchi][facei]
                },
                fields
            );

            forAll(speciesToY_, i)
            {
                label curSpeciesIndex = speciesToY_[i];
                Y[curSpeciesIndex].boundaryFieldRef()[patchi][facei] = interpData[i];
                /*if(Y.size() == Youtput.size())
                {
                    Youtput[curSpeciesIndex].boundaryFieldRef()[patchi][facei] = interpData[i];
                }*/
            }
            
            if(outputSpecies().size() == Youtput.size())
            {
                forAll(outputSpecies(), i)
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
Foam::tmp<Foam::volScalarField> Foam::premixedChemicalEquilibriumflameletLibrary::pvSource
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

Foam::tmp<Foam::volScalarField> Foam::premixedChemicalEquilibriumflameletLibrary::cMax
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
    // Update alpha, phi, egrStar, and Zst from Z and Egr
    updateZst(Z);

    const volScalarField zeroField
    (
        IOobject
        (
            "flameletCombustionLibrary::zero",
            Z.time().timeName(),
            Z.time(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    );

    // Create a list of pointers to the fields
    List<const volScalarField*> x{};
    x.append(&p);
    x.append(&Tu);
    x.append(&phi());
    x.append(&egrStar());
    x.append(&zeroField);
    tmp<volScalarField> tmaxC = interpolate(x,cMaxName_);

    volScalarField& maxC = tmaxC.ref();
    maxC.correctBoundaryConditions();

    return tmaxC;
}

Foam::tmp<Foam::volScalarField> Foam::premixedChemicalEquilibriumflameletLibrary::c0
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
    // Update alpha, phi, egrStar, and Zst from Z and Egr
    updateZst(Z);

    const volScalarField zeroField
    (
        IOobject
        (
            "flameletCombustionLibrary::zero",
            Z.time().timeName(),
            Z.time(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        Z.mesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fixedValueFvPatchScalarField::typeName
    );

    // Create a list of pointers to the fields
    Info << "Here" << endl;
    List<const volScalarField*> x{};
    x.append(&p);
    x.append(&Tu);
    x.append(&phi());
    x.append(&egrStar());
    x.append(&zeroField);
    tmp<volScalarField> tc0 = interpolate(x, c0Name_);
    

    volScalarField& c0 = tc0.ref();
    c0.correctBoundaryConditions();

    return tc0;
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
    return Z;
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
    return Z;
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


