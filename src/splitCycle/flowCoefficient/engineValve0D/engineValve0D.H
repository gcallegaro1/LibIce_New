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
    Foam::engineValve0D

Description

SourceFiles
    engineValve0DI.H
    engineValve0D.C
    engineValve0DIO.C

\*---------------------------------------------------------------------------*/

#ifndef engineValve0D_H
#define engineValve0D_H

#include "fvMesh.H"
#include "mathematicalConstants.H"
#include "Function1.H"
#include "engineTime.H"
#include "OFstream.H"
#include "fileName.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                         Class engineValve0D Declaration
\*---------------------------------------------------------------------------*/

class engineValve0D
{
    // Private data

        const engineTime& engineTime_;

        //- Description of data_
        autoPtr<Function1<scalar>> valveLift_;
        autoPtr<Function1<scalar>> valveCd_;

        scalar dv_;
        scalar nv_;

        scalar valveVel_;

        scalar CdMultiplier_;

        scalar openingCA_;

        scalar CdRevMultiplier_;

        word valveName_;

        fileName casePath_;

        OFstream valveLiftFile_;
        
        scalarField thetaLift_;
        scalarField actLift_;
        
        scalar clearance_;


    // Private Member Functions

        //- Disallow default bitwise copy construct
        engineValve0D(const engineValve0D&);

        //- Disallow default bitwise assignment
        void operator=(const engineValve0D&);

//        scalar adjustCrankAngle(const scalar&);


public:

    // Static data members

    // Constructors

        //- Construct from components
        engineValve0D(const engineTime& engineDB, const dictionary& dict);


    // Selectors

    //- Destructor
    ~engineValve0D();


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
