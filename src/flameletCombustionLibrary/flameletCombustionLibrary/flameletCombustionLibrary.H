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
    Foam::flameletCombustionLibrary

Description

SourceFiles
    flameletCombustionLibrary.C

\*---------------------------------------------------------------------------*/

#ifndef flameletCombustionLibrary_H
#define flameletCombustionLibrary_H

#include "autoPtr.H"
#include "runTimeSelectionTables.H"
#include "psiReactionThermo.H"

#include "thermoPhysicsTypes.H"
//#include "basicMultiComponentMixture.H"
#include "Time.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                         Class flameletCombustionLibrary Declaration
\*---------------------------------------------------------------------------*/

class flameletCombustionLibrary
{

protected:

        // species data
        dictionary dict_;
        const Time& Time_;

        labelList fuelIndexes_;
        label o2Index_;
        label n2Index_;
        label co2Index_;
        label h2oIndex_;

        label h2Index_;
        label coIndex_;

        scalar tMinForLibrary_;
        scalar tMaxForLibrary_;

        scalar ZMinForLibrary_;
        scalar ZMaxForLibrary_;

        scalar ZMinForLibrary_1;
        scalar ZMaxForLibrary_1;

        scalar ZMinForLibrary_2;
        scalar ZMaxForLibrary_2;
    
        Switch tabulateEnthalpy_;

private:

    // Private Member Functions

        //- Disallow default bitwise copy construct
        flameletCombustionLibrary(const flameletCombustionLibrary&);

        //- Disallow default bitwise assignment
        void operator=(const flameletCombustionLibrary&);

public:

        //- Runtime type information
        TypeName("flameletCombustionLibrary");

    // Static data members

        declareRunTimeSelectionTable
        (
            autoPtr,
            flameletCombustionLibrary,
            dictionary,
            (
                dictionary dict, const Time& T
            ),
            (dict, T)
        );

    // Constructors

        //- Construct from components
        flameletCombustionLibrary
        (
            dictionary dict, const Time& T
        );

    // Selectors

        //- Select null constructed
        static autoPtr<flameletCombustionLibrary> New
        (
            dictionary dict, const Time& T
        );

    //- Destructor
    virtual ~flameletCombustionLibrary();

    virtual tmp<volScalarField> pvSource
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
    ) const = 0;

    virtual void RRi
    (
        const scalar& deltaT,    
        volScalarField& pvS,        
        PtrList<volScalarField>& RRi,
        PtrList<volScalarField>& RROi,
        const volScalarField& Z,
        const volScalarField& Z2,
        const volScalarField& C,
        const volScalarField& C2,
        const volScalarField& ChiSt,
        const volScalarField& Tu,
        const volScalarField& p,
        const volScalarField& rho,
        const PtrList<volScalarField>& Y
    ) const 
    {
    
        notImplemented
        (
            "void Foam::flameletCombustionLibrary::RRi"
            "("
            "volScalarField& pvS,"        
            "PtrList<volScalarField>& RRi,"
            "PtrList<volScalarField>& RROi,"
            "const volScalarField& Z,"
            "const volScalarField& Z2,"
            "const volScalarField& C,"
            "const volScalarField& C2,"
            "const volScalarField& ChiSt,"
            "const volScalarField& Tu,"
            "const volScalarField& p"
            ") const"
        );

    }

    virtual volScalarField pv2Source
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
    ) const = 0;


    virtual volScalarField dcdp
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
        const volScalarField& pvs
    ) const = 0;

    virtual void updateComposition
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
    ) const = 0;


    virtual tmp<volScalarField> cMax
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
    ) const = 0;

    virtual tmp<volScalarField> c0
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
    ) const = 0;

    virtual volScalarField ignDly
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
    ) const = 0;

    virtual volScalarField dlyFunc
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
    ) const = 0;

    void setIndexes(const PtrList<volScalarField>& Y, const wordList& fuelIndexes);
    labelList fuelIndexes() const
    {
        return fuelIndexes_;
    }
    virtual const wordList& outputSpecies() const = 0;

    virtual inline const scalarField& cInterval() const = 0;
    virtual inline const scalarField& zInterval() const = 0;
    virtual inline const scalarField& tInterval() const = 0;
    virtual inline const scalarField& pInterval() const = 0;
    virtual inline const scalarField& z2Interval() const = 0;
    virtual inline const scalarField& c2Interval() const = 0;
    virtual inline const scalarField& ChiInterval() const = 0;
    
    virtual inline bool ChiNeeded() const
    {
        return false;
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
        return ZMinForLibrary_;
    }
    inline scalar ZMaxForLibrary() const
    {
        return ZMaxForLibrary_;
    }

    inline scalar ZMinForLibrary1() const
    {
        return ZMinForLibrary_1;
    }
    inline scalar ZMaxForLibrary1() const
    {
        return ZMaxForLibrary_1;
    }
    
    inline scalar ZMinForLibrary2() const
    {
        return ZMinForLibrary_2;
    }
    inline scalar ZMaxForLibrary2() const
    {
        return ZMaxForLibrary_2;
    }

    inline Switch tabulateEnthalpy() const
    {
        return tabulateEnthalpy_;
    }
    virtual bool assumeMixingLine() const = 0;
    virtual bool includeFuelEvaporation() const = 0;
    virtual scalar TFuelMixingLine() const = 0;

    virtual Switch limitIgnitionRange() const
    {
        return false;
    }

    virtual scalar minZIgnitionRange() const
    {
        return ZMinForLibrary_;
    }

    virtual scalar maxZIgnitionRange() const
    {
        return ZMaxForLibrary_;
    }

    virtual scalar minCOutOfIgnitionRange() const
    {
        return 0.0;
    }

    virtual Switch useNormalizedC() const
    {
        return false;
    }
    
    virtual Switch rhoInPvSource() const
    {
        return false;
    }

    virtual scalarField outputSpeciesW() const
    {
        return scalarField(0);
    }
    
    virtual scalar stoichiometricMixtureFraction() const = 0;
    
    virtual scalar stoichiometricMixtureFraction1() const = 0;
     
    virtual scalar stoichiometricMixtureFraction2() const = 0;

    const dictionary& chemistryTableProperties() const
    {
        return dict_;
    }

    virtual inline scalar alphaSt() const
    {
        // NOTE: keeping for compatibility, but this is correct only without EGR. 
        // Here I assume that the stoichiometricMixtureFraction of the tabulation is computed at 0% EGR
        // In Derived class this should be redefined loading alphaSt from table properties
        return 1.0 / (stoichiometricMixtureFraction()) - 1.0;
    }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
