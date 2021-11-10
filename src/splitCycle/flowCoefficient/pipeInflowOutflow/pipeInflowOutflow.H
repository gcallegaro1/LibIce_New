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
    Foam::pipeInflowOutflow

Description

SourceFiles
    pipeInflowOutflowI.H
    pipeInflowOutflow.C
    pipeInflowOutflowIO.C

\*---------------------------------------------------------------------------*/

#ifndef pipeInflowOutflow_H
#define pipeInflowOutflow_H

#include "fvMesh.H"
#include "mathematicalConstants.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                         Class pipeInflowOutflow Declaration
\*---------------------------------------------------------------------------*/

class pipeInflowOutflow
{
    // Private data

        //- Description of data_
        scalar Cd_;
        scalar d_;
        scalar flowArea_;
        scalar pInf_;
        scalar tInf_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        pipeInflowOutflow(const pipeInflowOutflow&);

        //- Disallow default bitwise assignment
        void operator=(const pipeInflowOutflow&);


public:

    // Static data members

    // Constructors

        //- Construct from components
        pipeInflowOutflow(const dictionary& dict);


    // Selectors

    //- Destructor
    ~pipeInflowOutflow();


    // Member Functions

        // Access
        const scalar& Cd()
        {
            return Cd_;
        }

        const scalar& d()
        {
            return d_;
        }

        const scalar& flowArea()
        {
            return flowArea_;
        }

        const scalar& pInf()
        {
            return pInf_;
        }

        const scalar& tInf()
        {
            return tInf_;
        }

        // return the mass flow rate

        scalar flowRate(const scalar& pPipe, const scalar& tPipe, const scalar& kPipe, const scalar& RPipe);

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
