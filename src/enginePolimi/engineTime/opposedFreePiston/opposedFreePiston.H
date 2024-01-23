/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2017-2019 OpenFOAM Foundation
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
    Foam::opposedFreePiston

Description
    Opposed free-piston engine configuration, each piston position is determined by a user-defined
    position according to time.

    The pistons' trajectory is specified in \c constant/engineGeometry using tables or separated files. The position is relative to the cylinder head,
    i.e. decreasing when compressing.

    For example,
    \verbatim
        piston1PositionTime  table ( (0 0.13) (0.020 0.03) );
        piston2PositionTime  table ( (0 0.13) (0.020 0.03) );
    \endverbatim

    or with a tableFile
    \verbatim
        piston1PositionTime  tableFile;
        piston1PositionTimeCoeffs
        {
            file                "data";
            outOfBounds         clamp;
            interpolationScheme linear;
        }
        
        piston2PositionTime  tableFile;
        piston2PositionTimeCoeffs
        {
            file                "data";
            outOfBounds         clamp;
            interpolationScheme linear;
        }
    \endverbatim

SourceFiles
    opposedFreePiston.C

\*---------------------------------------------------------------------------*/

#ifndef opposedFreePiston_H
#define opposedFreePiston_H

#include "engineTime.H"
#include "dictionary.H"
#include "dimensionedScalar.H"
#include "Function1.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class opposedFreePiston Declaration
\*---------------------------------------------------------------------------*/

class opposedFreePiston
:
    public engineTime
{
    // Private Data

        autoPtr<Function1<scalar>> piston1PositionTime_;
        autoPtr<Function1<scalar>> piston2PositionTime_;
        dimensionedScalar rpm_;

public:

    //- Runtime type information
    TypeName("opposedFreePiston");


    // Constructors

        //- Construct from objectRegistry arguments
        opposedFreePiston
        (
            const word& name,
            const fileName& rootPath,
            const fileName& caseName,
            const fileName& systemName = "system",
            const fileName& constantName = "constant",
            const fileName& dictName = "engineGeometry"
        );

        //- Disallow default bitwise copy construction
        opposedFreePiston(const opposedFreePiston&) = delete;


    //- Destructor
    virtual ~opposedFreePiston()
    {}


    // Member Functions

        // Conversion

            //- Calculate the piston position from the engine geometry
            //  and given crank angle.
            scalar piston1Position(const scalar theta) const;
            scalar piston2Position(const scalar theta) const;
            scalar pistonPosition(const scalar theta) const;
            

        // Access

            //- Return current engine time
            virtual scalar theta() const;

            //- Return time unit
            virtual word unit() const;

            //- Return engine time increment
            virtual scalar deltaTheta() const;

            const dimensionedScalar& rpm() const
            {
                Info << "rpm function" << endl;
                return rpm_;
                //return GREAT;
                //return dimensionedScalar("speed", dimless/dimTime, 1.0/6.0);
            }
    
    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const opposedFreePiston&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
