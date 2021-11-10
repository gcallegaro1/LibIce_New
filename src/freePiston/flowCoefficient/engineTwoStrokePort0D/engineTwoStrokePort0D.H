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
    Foam::engineTwoStrokePort0D

Description

SourceFiles
    engineTwoStrokePort0DI.H
    engineTwoStrokePort0D.C
    engineTwoStrokePort0DIO.C

\*---------------------------------------------------------------------------*/

#ifndef engineTwoStrokePort0D_H
#define engineTwoStrokePort0D_H

#include "fvMesh.H"
#include "mathematicalConstants.H"
#include "Function1.H"
#include "freePistonLinearGenerator.H"
#include "OFstream.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                         Class engineTwoStrokePort0D Declaration
\*---------------------------------------------------------------------------*/

class engineTwoStrokePort0D
{
    // Private data

        const freePistonLinearGenerator& engineTime_;

        //- Description of data_
       
        //- arc extension (in radians)
        scalar thetap_;        
        
        //- port heigth
        scalar Hp_;
        
        //- opening height of the port
        scalar Hinit_;
        
        //- angle of sector
        scalar angleOfSector_;
        
        // flow coefficient
        scalar Cd_;
        
        // number of ports
        label np_;
        

        scalar valveVel_;

        word name_;

        fileName pathFileName_;
        
        OFstream flowAreaSummary_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        engineTwoStrokePort0D(const engineTwoStrokePort0D&);

        //- Disallow default bitwise assignment
        void operator=(const engineTwoStrokePort0D&);

//        scalar adjustCrankAngle(const scalar&);


public:

    // Static data members

    // Constructors

        //- Construct from components
        engineTwoStrokePort0D(const freePistonLinearGenerator& engineDB, const dictionary& dict);


    // Selectors

    //- Destructor
    ~engineTwoStrokePort0D();


    // Member Functions

        // return the mass flow rate

        scalar flowRate
        (
            const scalar& pCyl,
            const scalar& tCyl,
            const scalar& kCyl,
            const scalar& RCyl,
            const scalar& pPipe,
            const scalar& tPipe,
            const scalar& kPipe,
            const scalar& RPipe,
            const scalar& theta,
            const word& name
        );

        scalar valveVel()
        {
            return valveVel_;
        }

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
