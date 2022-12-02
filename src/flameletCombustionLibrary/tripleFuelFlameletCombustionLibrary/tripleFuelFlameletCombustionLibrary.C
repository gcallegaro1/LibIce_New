/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2013 OpenFOAM Foundation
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

#include "tripleFuelFlameletCombustionLibrary.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(tripleFuelFlameletCombustionLibrary, 0);
    defineRunTimeSelectionTable(tripleFuelFlameletCombustionLibrary, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::tripleFuelFlameletCombustionLibrary::tripleFuelFlameletCombustionLibrary
(
    dictionary dict, const wordList fuel1Name, const wordList fuel2Name, const wordList fuel3Name, const Time& T
)
:

dict_(dict),
Time_(T),

fuel1Name_(fuel1Name),
fuel2Name_(fuel2Name),
fuel3Name_(fuel3Name),

chemistryTablePropertiesFuel1_
(
    IOobject
    (
        "chemistryTablePropertiesFuel1",
        Time_.constant(),
        Time_,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    )
),

chemistryTablePropertiesFuel2_
(
    IOobject
    (
        "chemistryTablePropertiesFuel2",
        Time_.constant(),
        Time_,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    )
),

chemistryTablePropertiesFuel3_
(
    IOobject
    (
        "chemistryTablePropertiesFuel3",
        Time_.constant(),
        Time_,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    )
),

flameletsFuel1_
(
    flameletCombustionLibrary::New
    (
        chemistryTablePropertiesFuel1_,
        Time_
    )
),


flameletsFuel2_
(
    flameletCombustionLibrary::New
    (
        chemistryTablePropertiesFuel2_,
        Time_
    )
),

flameletsFuel3_
(
    flameletCombustionLibrary::New
    (
        chemistryTablePropertiesFuel3_,
        Time_
    )
),


tMinForLibrary_(SMALL),
tMaxForLibrary_(GREAT),

outputSpeciesFuel1ToGlobalOutputSpeciesAddressing_(0),
outputSpeciesFuel2ToGlobalOutputSpeciesAddressing_(0),
outputSpeciesFuel3ToGlobalOutputSpeciesAddressing_(0),
outputSpeciesGlobalNames_(0)

{
    setOutputSpecies();
}




// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::tripleFuelFlameletCombustionLibrary::~tripleFuelFlameletCombustionLibrary()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::tripleFuelFlameletCombustionLibrary::setIndexes(const PtrList<volScalarField>& Y, const wordList& fuelNames)
{

    for(label f1n = 0; f1n < fuel1Name_.size(); f1n++)
    {
        Info << "fuel1 name: " << wordList(1,fuelNames[f1n]) << endl;
        flameletsFuel1_->setIndexes(Y, wordList(1,fuelNames[f1n]));
    }

    for(label f2n = fuel1Name_.size(); f2n < fuel1Name_.size()+fuel2Name_.size(); f2n++)
    {
        Info << "fuel2 name: " << wordList(1,fuelNames[f2n]) << endl;
        flameletsFuel2_->setIndexes(Y, wordList(1,fuelNames[f2n]));
    }

    for(label f3n = fuel1Name_.size()+fuel2Name_.size(); f3n < fuelNames.size(); f3n++)
    {
        Info << "fuel3 name: " << wordList(1,fuelNames[f3n]) << endl;
        flameletsFuel3_->setIndexes(Y, wordList(1,fuelNames[f3n]));
    }
    
}


Foam::volScalarField Foam::tripleFuelFlameletCombustionLibrary::pvSource
(
    const scalar& deltaT,
    const volScalarField& ZFuel1,
    const volScalarField& ZFuel2,
    const volScalarField& ZFuel3,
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
)
{

//     volScalarField A1 = (1 - Z)/(1 + ZFuel2/(ZFuel1 + SMALL) + ZFuel3/(ZFuel1 + SMALL));
//     volScalarField A2 = (1 - Z)/(1 + ZFuel1/(ZFuel2 + SMALL) + ZFuel3/(ZFuel2 + SMALL));
//     volScalarField A3 = 1 - Z - A1 - A2;
//     volScalarField Zc1 = ZFuel1/(ZFuel1 + A1 + SMALL);
//     volScalarField Zc2 = ZFuel2/(ZFuel2 + A2 + SMALL);
//     volScalarField Zc3 = ZFuel3/(ZFuel3 + A3 + SMALL);

    volScalarField pvSource1 =
    flameletsFuel1_->pvSource
    (
        deltaT,
//         Zc1,
        Z,
        Z2,
        C,
        C2,
        ChiSt,
        Tu,
        p,
        rho,
        Y,
        h,
        Sh
    );

    volScalarField pvSource2 =
    flameletsFuel2_->pvSource
    (
        deltaT,
//         Zc2,
        Z,
        Z2,
        C,
        C2,
        ChiSt,
        Tu,
        p,
        rho,
        Y,
        h,
        Sh
    );
    
    volScalarField pvSource3 =
    flameletsFuel3_->pvSource
    (
        deltaT,
//         Zc3,
        Z,
        Z2,
        C,
        C2,
        ChiSt,
        Tu,
        p,
        rho,
        Y,
        h,
        Sh
    );

    volScalarField ZRatio1 = ZFuel1/(Z+SMALL);
    volScalarField ZRatio2 = ZFuel2/(Z+SMALL);
    volScalarField ZRatio3 = ZFuel3/(Z+SMALL);
    
    forAll(ZRatio1, celli)
    {
        if(ZFuel1[celli] < SMALL)
            ZRatio1[celli] = 0;
        if(ZFuel2[celli] < SMALL)
            ZRatio2[celli] = 0;
        if(ZFuel3[celli] < SMALL)
            ZRatio3[celli] = 0;
    }

//     return ZRatio1*pvSource1 + ZRatio2*pvSource2 + ZRatio3*pvSource3;
//     return ZRatio1*pvSource1 + ZRatio2*pvSource2 + (1-ZRatio1-ZRatio2)*pvSource3;
    return (1-ZRatio2-ZRatio3)*pvSource1 + ZRatio2*pvSource2 + ZRatio3*pvSource3;

}


void Foam::tripleFuelFlameletCombustionLibrary::updateComposition
(
    const volScalarField& ZFuel1,
    const volScalarField& ZFuel2,
    const volScalarField& ZFuel3,
    PtrList<volScalarField>& Y,
    PtrList<volScalarField>& Youtput,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& ChiSt,
    const volScalarField& Tu,
    const volScalarField& p
)
{

    Info << "In update composition" << endl;


    PtrList<volScalarField> YZ1(Y.size());
    PtrList<volScalarField> YZ2(Y.size());
    PtrList<volScalarField> YZ3(Y.size());

    forAll(YZ1, ns)
    {
        YZ1.set(ns, new volScalarField("z1"+Y[ns].name(), Y[ns]));
        YZ2.set(ns, new volScalarField("z2"+Y[ns].name(), Y[ns]));
        YZ3.set(ns, new volScalarField("z3"+Y[ns].name(), Y[ns]));
    }

    PtrList<volScalarField> YoutputZ1(flameletsFuel1_->outputSpecies().size());
    PtrList<volScalarField> YoutputZ2(flameletsFuel2_->outputSpecies().size());
    PtrList<volScalarField> YoutputZ3(flameletsFuel3_->outputSpecies().size());

    forAll(YoutputZ1, ns)
    {
        YoutputZ1.set(ns, new volScalarField("z1-output"+flameletsFuel1_->outputSpecies()[ns], 0.0*Y[0]));
    }

    forAll(YoutputZ2, ns)
    {
        YoutputZ2.set(ns, new volScalarField("z2-output"+flameletsFuel2_->outputSpecies()[ns], 0.0*Y[0]));
    }
    
    forAll(YoutputZ3, ns)
    {
        YoutputZ3.set(ns, new volScalarField("z3-output"+flameletsFuel3_->outputSpecies()[ns], 0.0*Y[0]));
    }

//     volScalarField A1 = (1 - Z)/(1 + ZFuel2/(ZFuel1 + SMALL) + ZFuel3/(ZFuel1 + SMALL));
//     volScalarField A2 = (1 - Z)/(1 + ZFuel1/(ZFuel2 + SMALL) + ZFuel3/(ZFuel2 + SMALL));
//     volScalarField A3 = 1 - Z - A1 - A2;
//     volScalarField Zc1 = ZFuel1/(ZFuel1 + A1 + SMALL);
//     volScalarField Zc2 = ZFuel2/(ZFuel2 + A2 + SMALL);
//     volScalarField Zc3 = ZFuel3/(ZFuel3 + A3 + SMALL);

    flameletsFuel1_->updateComposition
    (
        YZ1,
        YoutputZ1,
//         Zc1,
        Z,
        Z2,
        C,
        C2,
        ChiSt,
        Tu,
        p
    );


    flameletsFuel2_->updateComposition
    (
        YZ2,
        YoutputZ2,
//         Zc2,
        Z,
        Z2,
        C,
        C2,
        ChiSt,
        Tu,
        p
    );
    
    flameletsFuel3_->updateComposition
    (
        YZ3,
        YoutputZ3,
//         Zc3,
        Z,
        Z2,
        C,
        C2,
        ChiSt,
        Tu,
        p
    );

    volScalarField ZRatio1 = ZFuel1/(Z+SMALL);
    volScalarField ZRatio2 = ZFuel2/(Z+SMALL);
    volScalarField ZRatio3 = ZFuel3/(Z+SMALL);
    
    forAll(ZRatio1, celli)
    {
        if(ZFuel1[celli] < SMALL)
            ZRatio1[celli] = 0;
        if(ZFuel2[celli] < SMALL)
            ZRatio2[celli] = 0;
        if(ZFuel3[celli] < SMALL)
            ZRatio3[celli] = 0;
    }

    forAll(Y, ns)
    {
//         Y[ns] = ZRatio1 * YZ1[ns] + ZRatio2 * YZ2[ns] + ZRatio3 * YZ3[ns];
//         Y[ns] = ZRatio1 * YZ1[ns] + ZRatio2 * YZ2[ns] + (1-ZRatio1-ZRatio2) * YZ3[ns];
        Y[ns] =  (1-ZRatio2-ZRatio3) * YZ1[ns] + ZRatio2 * YZ2[ns] + ZRatio3 * YZ3[ns];
        Y[ns].correctBoundaryConditions();
    }

    if(Youtput.size())
    {
        forAll(YoutputZ1, oi)
        {
            label curIndex = outputSpeciesFuel1ToGlobalOutputSpeciesAddressing_[oi];
            Youtput[curIndex] = 0.0;
//             Youtput[curIndex] = ZRatio1*YoutputZ1[oi];
            Youtput[curIndex] = (1-ZRatio2-ZRatio3)*YoutputZ1[oi];
        }

        forAll(YoutputZ2, oi)
        {
            label curIndex = outputSpeciesFuel2ToGlobalOutputSpeciesAddressing_[oi];
            Youtput[curIndex] += ZRatio2*YoutputZ2[oi];
        }
        
        forAll(YoutputZ3, oi)
        {
            label curIndex = outputSpeciesFuel3ToGlobalOutputSpeciesAddressing_[oi];
            Youtput[curIndex] += ZRatio3*YoutputZ3[oi];
//             Youtput[curIndex] += (1-ZRatio1-ZRatio2)*YoutputZ3[oi];
        }
    }
        
    Info << "Exit update composition" << endl;
    
}

Foam::volScalarField Foam::tripleFuelFlameletCombustionLibrary::c0
(
    const scalar& deltaT,
    const volScalarField& ZFuel1,
    const volScalarField& ZFuel2,
    const volScalarField& ZFuel3,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& ChiSt,
    const volScalarField& Tu,
    const volScalarField& p,
    volScalarField& Sh
)
{
//     volScalarField A1 = (1 - Z)/(1 + ZFuel2/(ZFuel1 + SMALL) + ZFuel3/(ZFuel1 + SMALL));
//     volScalarField A2 = (1 - Z)/(1 + ZFuel1/(ZFuel2 + SMALL) + ZFuel3/(ZFuel2 + SMALL));
//     volScalarField A3 = 1 - Z - A1 - A2;
//     volScalarField Zc1 = ZFuel1/(ZFuel1 + A1 + SMALL);
//     volScalarField Zc2 = ZFuel2/(ZFuel2 + A2 + SMALL);
//     volScalarField Zc3 = ZFuel3/(ZFuel3 + A3 + SMALL);
    
    volScalarField c0Fuel1 =
    flameletsFuel1_->c0
    (
        deltaT,
//         Zc1,
        Z,
        Z2,
        C,
        C2,
        ChiSt,
        Tu,
        p,
        Sh
    );

    volScalarField c0Fuel2 =
    flameletsFuel2_->c0
    (
        deltaT,
//         Zc2,
        Z,
        Z2,
        C,
        C2,
        ChiSt,
        Tu,
        p,
        Sh
    );
    
    volScalarField c0Fuel3 =
    flameletsFuel3_->c0
    (
        deltaT,
//         Zc3,
        Z,
        Z2,
        C,
        C2,
        ChiSt,
        Tu,
        p,
        Sh
    );

    volScalarField ZRatio1 = ZFuel1/(Z+SMALL);
    volScalarField ZRatio2 = ZFuel2/(Z+SMALL);
    volScalarField ZRatio3 = ZFuel3/(Z+SMALL);
    
    forAll(ZRatio1, celli)
    {
        if(ZFuel1[celli] < SMALL)
            ZRatio1[celli] = 0;
        if(ZFuel2[celli] < SMALL)
            ZRatio2[celli] = 0;
        if(ZFuel3[celli] < SMALL)
            ZRatio3[celli] = 0;
    }

//     return ZRatio1*c0Fuel1 + ZRatio2*c0Fuel2 + ZRatio3*c0Fuel3;
//     return ZRatio1*c0Fuel1 + ZRatio2*c0Fuel2 + (1-ZRatio1-ZRatio2)*c0Fuel3;
    return (1-ZRatio2-ZRatio3)*c0Fuel1 + ZRatio2*c0Fuel2 + ZRatio3*c0Fuel3;

}

Foam::volScalarField Foam::tripleFuelFlameletCombustionLibrary::cMax
(
    const scalar& deltaT,
    const volScalarField& ZFuel1,
    const volScalarField& ZFuel2,
    const volScalarField& ZFuel3,
    const volScalarField& Z,
    const volScalarField& Z2,
    const volScalarField& C,
    const volScalarField& C2,
    const volScalarField& ChiSt,
    const volScalarField& Tu,
    const volScalarField& p,
    volScalarField& Sh
)
{
//     volScalarField A1 = (1 - Z)/(1 + ZFuel2/(ZFuel1 + SMALL) + ZFuel3/(ZFuel1 + SMALL));
//     volScalarField A2 = (1 - Z)/(1 + ZFuel1/(ZFuel2 + SMALL) + ZFuel3/(ZFuel2 + SMALL));
//     volScalarField A3 = 1 - Z - A1 - A2;
//     volScalarField Zc1 = ZFuel1/(ZFuel1 + A1 + SMALL);
//     volScalarField Zc2 = ZFuel2/(ZFuel2 + A2 + SMALL);
//     volScalarField Zc3 = ZFuel3/(ZFuel3 + A3 + SMALL);
    
    volScalarField cMaxFuel1 =
    flameletsFuel1_->cMax
    (
        deltaT,
//         Zc1,
        Z,
        Z2,
        C,
        C2,
        ChiSt,
        Tu,
        p,
        Sh
    );

    volScalarField cMaxFuel2 =
    flameletsFuel2_->cMax
    (
        deltaT,
//         Zc2,
        Z,
        Z2,
        C,
        C2,
        ChiSt,
        Tu,
        p,
        Sh
    );
    
    volScalarField cMaxFuel3 =
    flameletsFuel3_->cMax
    (
        deltaT,
//         Zc3,
        Z,
        Z2,
        C,
        C2,
        ChiSt,
        Tu,
        p,
        Sh
    );

    volScalarField ZRatio1 = ZFuel1/(Z+SMALL);
    volScalarField ZRatio2 = ZFuel2/(Z+SMALL);
    volScalarField ZRatio3 = ZFuel3/(Z+SMALL);
    
    forAll(ZRatio1, celli)
    {
        if(ZFuel1[celli] < SMALL)
            ZRatio1[celli] = 0;
        if(ZFuel2[celli] < SMALL)
            ZRatio2[celli] = 0;
        if(ZFuel3[celli] < SMALL)
            ZRatio3[celli] = 0;
    }
    
//     return ZRatio1*cMaxFuel1 + ZRatio2*cMaxFuel2 + ZRatio3*cMaxFuel3;
//     return ZRatio1*cMaxFuel1 + ZRatio2*cMaxFuel2 + (1-ZRatio1-ZRatio2)*cMaxFuel3;
    return (1-ZRatio2-ZRatio3)*cMaxFuel1 + ZRatio2*cMaxFuel2 + ZRatio3*cMaxFuel3;

}

void Foam::tripleFuelFlameletCombustionLibrary::setOutputSpecies()
{
    wordList outputSpeciesNamesFuel1(flameletsFuel1_->outputSpecies());
    wordList outputSpeciesNamesFuel2(flameletsFuel2_->outputSpecies());
    wordList outputSpeciesNamesFuel3(flameletsFuel3_->outputSpecies());

    scalarField outputSpeciesWFuel1(flameletsFuel1_->outputSpeciesW());
    scalarField outputSpeciesWFuel2(flameletsFuel2_->outputSpeciesW());
    scalarField outputSpeciesWFuel3(flameletsFuel3_->outputSpeciesW());

    Info << "fuel 1" << outputSpeciesNamesFuel1 << endl;
    Info << "fuel 2" << outputSpeciesNamesFuel2 << endl;
    Info << "fuel 3" << outputSpeciesNamesFuel3 << endl;

    outputSpeciesFuel1ToGlobalOutputSpeciesAddressing_.setSize(outputSpeciesNamesFuel1.size(), -1);
    outputSpeciesFuel2ToGlobalOutputSpeciesAddressing_.setSize(outputSpeciesNamesFuel2.size(), -1);
    outputSpeciesFuel3ToGlobalOutputSpeciesAddressing_.setSize(outputSpeciesNamesFuel3.size(), -1);

    outputSpeciesGlobalNames_ = outputSpeciesNamesFuel1;
    outputSpeciesGlobalW_ = outputSpeciesWFuel1;
    
    forAll(outputSpeciesFuel1ToGlobalOutputSpeciesAddressing_, i)
    {
        outputSpeciesFuel1ToGlobalOutputSpeciesAddressing_[i] = i;
    }

    forAll(outputSpeciesNamesFuel2, i)
    {

        bool foundOutputSpecie = false;

        forAll(outputSpeciesGlobalNames_, j)
        {
            if(outputSpeciesNamesFuel2[i] == outputSpeciesGlobalNames_[j])
            {
                foundOutputSpecie = true;
                outputSpeciesFuel2ToGlobalOutputSpeciesAddressing_[i] = j;
            }
        }

        if(!foundOutputSpecie)
        {
            label curSize = outputSpeciesGlobalNames_.size();
            outputSpeciesGlobalNames_.setSize(curSize+1);
            outputSpeciesGlobalW_.setSize(curSize+1);
            outputSpeciesFuel2ToGlobalOutputSpeciesAddressing_[i] = curSize;
            outputSpeciesGlobalNames_.setSize(curSize+1);
            outputSpeciesGlobalNames_[curSize] = outputSpeciesNamesFuel2[i];
            outputSpeciesGlobalW_[curSize] = outputSpeciesWFuel2[i];
        }
    }
    
    forAll(outputSpeciesNamesFuel3, i)
    {

        bool foundOutputSpecie = false;

        forAll(outputSpeciesGlobalNames_, j)
        {
            if(outputSpeciesNamesFuel3[i] == outputSpeciesGlobalNames_[j])
            {
                foundOutputSpecie = true;
                outputSpeciesFuel3ToGlobalOutputSpeciesAddressing_[i] = j;
            }
        }

        if(!foundOutputSpecie)
        {
            label curSize = outputSpeciesGlobalNames_.size();
            outputSpeciesGlobalNames_.setSize(curSize+1);
            outputSpeciesGlobalW_.setSize(curSize+1);
            outputSpeciesFuel3ToGlobalOutputSpeciesAddressing_[i] = curSize;
            outputSpeciesGlobalNames_.setSize(curSize+1);
            outputSpeciesGlobalNames_[curSize] = outputSpeciesNamesFuel3[i];
            outputSpeciesGlobalW_[curSize] = outputSpeciesWFuel3[i];
        }
    }
    
    Info << "Output species are: " << outputSpeciesGlobalNames_ << endl;
    Info << "outputSpeciesFuel1ToGlobalOutputSpeciesAddressing = " << outputSpeciesFuel1ToGlobalOutputSpeciesAddressing_ << endl;
    Info << "outputSpeciesFuel2ToGlobalOutputSpeciesAddressing = " << outputSpeciesFuel2ToGlobalOutputSpeciesAddressing_ << endl;
    Info << "outputSpeciesFuel3ToGlobalOutputSpeciesAddressing = " << outputSpeciesFuel3ToGlobalOutputSpeciesAddressing_ << endl;

    
}

void Foam::tripleFuelFlameletCombustionLibrary::checkTables()
{

    if(flameletsFuel1_->assumeMixingLine() != flameletsFuel2_->assumeMixingLine() 
        ||
       flameletsFuel2_->assumeMixingLine() != flameletsFuel3_->assumeMixingLine()
        ||
       flameletsFuel1_->assumeMixingLine() != flameletsFuel3_->assumeMixingLine()
    )
    {
        FatalErrorIn("Different mixing lines assumptions between the two tables") << abort(FatalError);
    }
    if(flameletsFuel1_->includeFuelEvaporation() != flameletsFuel2_->includeFuelEvaporation()
        ||
       flameletsFuel2_->includeFuelEvaporation() != flameletsFuel3_->includeFuelEvaporation()
        ||
       flameletsFuel1_->includeFuelEvaporation() != flameletsFuel3_->includeFuelEvaporation()
    )
    {
        FatalErrorIn("Different assumptions on fuel evaporation between the two tables") << abort(FatalError);
    }

    if(flameletsFuel1_->assumeMixingLine() && flameletsFuel2_->assumeMixingLine() && flameletsFuel3_->assumeMixingLine())
    {
        Info << "Fuel 1 is " << fuel1Name_ << ", Tfuel = " << flameletsFuel1_->TFuelMixingLine() << endl;
        Info << "Fuel 2 is " << fuel2Name_ << ", Tfuel = " << flameletsFuel2_->TFuelMixingLine() << endl;
        Info << "Fuel 3 is " << fuel3Name_ << ", Tfuel = " << flameletsFuel3_->TFuelMixingLine() << endl;
    }

}



// ************************************************************************* //
