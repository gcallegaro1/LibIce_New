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

Namespace
    Foam::laminarFlameSpeedModels

Description
    Namespace for laminar flame speed models


Class
    Foam::laminarFlameSpeed

Description
    Abstract class for laminar flame speed

SourceFiles
    laminarFlameSpeed.C
    laminarFlameSpeedNew.C

\*---------------------------------------------------------------------------*/

#ifndef laminarFlameSpeed_H
#define laminarFlameSpeed_H

#include "psiReactionThermo.H"
#include "psiuReactionThermo.H"

#include "autoPtr.H"
#include "runTimeSelectionTables.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class laminarFlameSpeed Declaration
\*---------------------------------------------------------------------------*/

class laminarFlameSpeed
{

protected:

    // Protected data

//        const psiuReactionThermo& psiuReactionThermo_;
//        const psiReactionThermo& psiReactionThermo_;

        //- Fuel
        word fuel_;

        //- reference to unburned gas temperature
        const volScalarField& Tu_;

        //- reference to pressure
        const volScalarField& p_;

        //- reference to mixture fraction
        const volScalarField& Z_;

private:

    // Private Member Functions

        //- Construct as copy (not implemented)
        laminarFlameSpeed(const laminarFlameSpeed&);
        void operator=(const laminarFlameSpeed&);


public:

    //- Runtime type information
    TypeName("laminarFlameSpeed");


    // Declare run-time constructor selection table


        declareRunTimeSelectionTable
        (
            autoPtr,
            laminarFlameSpeed,
            dictionary,
            (
                const dictionary& dict,
                const volScalarField& Tu,
                const volScalarField& p,
                const volScalarField& Z
            ),
            (dict, Tu, p, Z)
        );


    // Constructors

        //- Construct from dictionary and psiuReactionThermo
        laminarFlameSpeed
        (
            const dictionary&,
            const volScalarField&,
            const volScalarField&,
            const volScalarField&
        );


    // Selector


        static autoPtr<laminarFlameSpeed> New
        (
            const volScalarField&,
            const volScalarField&,
            const volScalarField&
        );


    //- Destructor
    virtual ~laminarFlameSpeed();


    // Member functions

        //- Return the laminar flame speed [m/s]
        virtual tmp<volScalarField> operator()() const = 0;

        //- Return the laminar flame speed [m/s]
        virtual tmp<volScalarField> SuFromBetaPDF
        (
            const volScalarField& Z, 
            const volScalarField& Z2, 
            scalar stoichiometricMixtureFraction, 
            const volScalarField& alphaPDF,
            const volScalarField& betaPDF
        ) const = 0;

        const volScalarField& Tu() const
        {
            return Tu_;
        }
        
        //- Return the laminar flame thickness [m]
        virtual tmp<volScalarField> deltaL() const = 0;
        
        //- Return the global stoichiometric air-fuel ratio [-]
        virtual tmp<volScalarField> alphaStoich() const = 0;

        //- Return the tabulated data whose name is "tabDataName".
        //  If not overloaded in derived classes, it returns a
        //  dimensionless volScalarField initialized at 0.
        virtual tmp<volScalarField> getFromTable
        (
            const word& tabDataName
        )  const;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
