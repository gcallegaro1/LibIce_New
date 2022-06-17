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
    Foam::splitCycle

Description
    Manage time in terms of engine RPM and crank-angle.

    When splitCycle is in effect, the userTime is reported in degrees
    crank-angle instead of in seconds. The RPM to be used is specified in
    \c constant/engineGeometry. If only a time conversion is required,
    the geometric engine parameters can be dropped or set to zero.

    For example,
    \verbatim
        rpm             rpm  [0 0 -1 0 0]  2000;

        conRodLength    conRodLength  [0 1 0 0 0] 0.0;
        bore            bore          [0 1 0 0 0] 0.0;
        stroke          stroke        [0 1 0 0 0] 0.0;
        clearance       clearance     [0 1 0 0 0] 0.0;
    \endverbatim

SourceFiles
    splitCycle.C

\*---------------------------------------------------------------------------*/

#ifndef splitCycle_H
#define splitCycle_H

#include "engineTime.H"
#include "crankConRod.H"
#include "dictionary.H"
#include "dimensionedScalar.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class splitCycle Declaration
\*---------------------------------------------------------------------------*/

class splitCycle
:
    public crankConRod
{
    // Private Data

        //- RPM is required
        dimensionedScalar rpmC_;

        //- Optional engine geometry parameters
        dimensionedScalar conRodLengthC_;
        dimensionedScalar boreC_;
        dimensionedScalar strokeC_;
        dimensionedScalar clearanceC_;
        dimensionedScalar pinOffsetC_;

        scalar thetaAtMinDisplacementC_;

        scalar thetaOffset_;


    // Private Member Functions

        //- Adjust read time values
        void timeAdjustment();


public:

    //- Runtime type information
    TypeName("splitCycle");


    // Constructors

        //- Construct from objectRegistry arguments
        splitCycle
        (
            const word& name,
            const fileName& rootPath,
            const fileName& caseName,
            const fileName& systemName = "system",
            const fileName& constantName = "constant",
            const fileName& dictName = "engineGeometry"
        );

        //- Disallow default bitwise copy construction
        splitCycle(const splitCycle&) = delete;


    //- Destructor
    virtual ~splitCycle()
    {}


    // Member Functions

        // Conversion

            scalar pistonPositionC(const scalar theta) const;
            
            //- Return the engines current operating RPM
            const dimensionedScalar& rpmC() const
            {
                return rpmC_;
            }


            //- Return the engines connecting-rod length
            const dimensionedScalar& conRodLengthC() const
            {
                return conRodLengthC_;
            }

            //- Return the engines bore
            const dimensionedScalar& boreC() const
            {
                return boreC_;
            }

            //- Return the engines stroke
            const dimensionedScalar& strokeC() const
            {
                return strokeC_;
            }

            //- Return the engines clearance-gap
            const dimensionedScalar& clearanceC() const
            {
                return clearanceC_;
            }

            //- Return the engines clearance-gap
            const dimensionedScalar& pinOffsetC() const
            {
                return pinOffsetC_;
            }


            //- Return current piston position
            dimensionedScalar pistonPositionC() const;

            //- Return piston displacement for current time step
            dimensionedScalar pistonDisplacementC() const;

            //- Return piston speed for current time step
            dimensionedScalar pistonSpeedC() const;

            //- Return crank angle corresponding to minimum piston position
            scalar thetaAtMinDisplacementC() const;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
