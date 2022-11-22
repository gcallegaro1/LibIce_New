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

Class
    Foam::tripleFuelFlameletCombustionLibrary

Description

SourceFiles
    tripleFuelFlameletCombustionLibrary.C

\*---------------------------------------------------------------------------*/

#ifndef tripleFuelFlameletCombustionLibrary_H
#define tripleFuelFlameletCombustionLibrary_H

#include "autoPtr.H"
#include "runTimeSelectionTables.H"
#include "psiReactionThermo.H"

#include "thermoPhysicsTypes.H"
//#include "basicMultiComponentMixture.H"
#include "Time.H"

#include "flameletCombustionLibrary.H"

#include "scalarIOList.H"

#include "IFstream.H"
#include "flameletCombustionLibraryFunctions.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                         Class tripleFuelFlameletCombustionLibrary Declaration
\*---------------------------------------------------------------------------*/

class tripleFuelFlameletCombustionLibrary
{

protected:

    enum fuelNames{Fuel1, Fuel2, Fuel3};

private:

    dictionary dict_;
    const Time& Time_;

    wordList fuel1Name_; // TODO wordList
    wordList fuel2Name_;
    wordList fuel3Name_;

    IOdictionary chemistryTablePropertiesFuel1_;
    IOdictionary chemistryTablePropertiesFuel2_;
    IOdictionary chemistryTablePropertiesFuel3_;

    autoPtr<flameletCombustionLibrary> flameletsFuel1_; // TODO cange to a single autoPtrList
    autoPtr<flameletCombustionLibrary> flameletsFuel2_;
    autoPtr<flameletCombustionLibrary> flameletsFuel3_;

    labelList fuelIndexes_;
    label o2Index_;
    label n2Index_;
    label co2Index_;
    label h2oIndex_;

    label h2Index_;
    label coIndex_;
    
    scalar tMinForLibrary_;
    scalar tMaxForLibrary_;

    labelList outputSpeciesFuel1ToGlobalOutputSpeciesAddressing_; // TODO cange to a single list
    labelList outputSpeciesFuel2ToGlobalOutputSpeciesAddressing_;
    labelList outputSpeciesFuel3ToGlobalOutputSpeciesAddressing_;
    wordList outputSpeciesGlobalNames_;

    scalarField outputSpeciesGlobalW_;

    // Private Member Functions

    void checkTables();

    //- Disallow default bitwise copy construct
    tripleFuelFlameletCombustionLibrary(const tripleFuelFlameletCombustionLibrary&);

    //- Disallow default bitwise assignment
    void operator=(const tripleFuelFlameletCombustionLibrary&);

public:


    //- Runtime type information
   TypeName("tripleFuelFlameletCombustionLibrary");
   
   // Static data members

        declareRunTimeSelectionTable
        (
            autoPtr,
            tripleFuelFlameletCombustionLibrary,
            dictionary,
            (
                dictionary dict, const wordList fuel1Name, const wordList fuel2Name, const wordList fuel3Name, const Time& T // TODO wordList
            ),
            (dict, fuel1Name, fuel2Name, fuel3Name, T)
        );


    // Constructors

    //- Construct from components
    tripleFuelFlameletCombustionLibrary
    (
        dictionary dict, const wordList fuel1Name, const wordList fuel2Name, const wordList fuel3Name, const Time& T
    );

    //- Destructor
    virtual ~tripleFuelFlameletCombustionLibrary();

    volScalarField pvSource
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
    );

    void updateComposition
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
    );


    volScalarField cMax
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
    );

    volScalarField c0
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
    ); 

    void setIndexes(const PtrList<volScalarField>& Y, const wordList& fuelIndexes);

    void setOutputSpecies();

    wordList outputSpecies() const
    {
        return outputSpeciesGlobalNames_;
    }

    bool assumeMixingLine() const
    {
        return flameletsFuel1_->assumeMixingLine();
    }

    bool includeFuelEvaporation() const
    {
        return flameletsFuel1_->includeFuelEvaporation();
    }

    scalar TFuel1MixingLine() const
    {
        return flameletsFuel1_->TFuelMixingLine();
    }

    scalar TFuel2MixingLine() const
    {
        return flameletsFuel2_->TFuelMixingLine();
    }
    
    scalar TFuel3MixingLine() const
    {
        return flameletsFuel3_->TFuelMixingLine();
    }

    scalar stoichiometricMixtureFraction() const
    {
        return flameletsFuel1_->stoichiometricMixtureFraction();
    }

    inline scalar tMinForLibrary() const
    {
        return tMinForLibrary_;
    }
    inline scalar tMaxForLibrary() const
    {
        return tMaxForLibrary_;
    }
    
    inline scalar ZMinForLibrary() const
    {
        if(flameletsFuel2_->ZMinForLibrary() > flameletsFuel3_->ZMinForLibrary())
            return max(flameletsFuel1_->ZMinForLibrary(), flameletsFuel2_->ZMinForLibrary());
        else
            return max(flameletsFuel1_->ZMinForLibrary(), flameletsFuel3_->ZMinForLibrary());
    }
    inline scalar ZMaxForLibrary() const
    {
        if(flameletsFuel2_->ZMaxForLibrary() < flameletsFuel3_->ZMaxForLibrary())
            return min(flameletsFuel1_->ZMaxForLibrary(), flameletsFuel2_->ZMaxForLibrary());
        else
            return min(flameletsFuel1_->ZMaxForLibrary(), flameletsFuel3_->ZMaxForLibrary());
    }

    const autoPtr<flameletCombustionLibrary>& flameletsFuel1()
    {   
        return flameletsFuel1_;
    }
    const autoPtr<flameletCombustionLibrary>& flameletsFuel2()
    {
        return flameletsFuel2_;
    }
    const autoPtr<flameletCombustionLibrary>& flameletsFuel3()
    {
        return flameletsFuel3_;
    }

    virtual scalarField outputSpeciesW() const
    {
        return outputSpeciesGlobalW_;
    }

    labelList fuelIndexes() const
    {
        return fuelIndexes_;
    }

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
