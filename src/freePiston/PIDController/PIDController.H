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
    Foam::PIDController

Description

SourceFiles
    PIDControllerI.H
    PIDController.C
    PIDControllerIO.C

\*---------------------------------------------------------------------------*/

#ifndef PIDController_H
#define PIDController_H

#include "fvMesh.H"
#include "mathematicalConstants.H"
#include "Function1.H"
#include "engineTime.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                         Class PIDController Declaration
\*---------------------------------------------------------------------------*/

class PIDController
{
    // Private data

        dictionary PIDdict_;
        
        word name_;
        
        scalar kP_;
        scalar kI_;
        scalar kD_;
        scalar refValue_;
        scalar intErr_;
        scalar err0_;
        label stepCounter_;
        Switch active_;
        Switch relative_;
        bool setAbsoluteValue_;
        scalar absoluteValue_;
        


    // Private Member Functions

        //- Disallow default bitwise copy construct
        PIDController(const PIDController&);

        //- Disallow default bitwise assignment
        void operator=(const PIDController&);

//        scalar adjustCrankAngle(const scalar&);


public:

    // Static data members

    // Constructors

        //- Construct from components
        PIDController(const dictionary& dict, const word& name);


    // Selectors

    //- Destructor
    ~PIDController();


    // Member Functions

        // return the mass flow rate

        void setControlValue
        (
            scalar& p,
            const scalar& controlParam
        );

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
