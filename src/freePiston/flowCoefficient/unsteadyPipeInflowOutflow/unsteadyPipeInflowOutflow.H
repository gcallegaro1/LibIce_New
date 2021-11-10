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
    Foam::unsteadyPipeInflowOutflow

Description

SourceFiles
    unsteadyPipeInflowOutflowI.H
    unsteadyPipeInflowOutflow.C
    unsteadyPipeInflowOutflowIO.C

\*---------------------------------------------------------------------------*/

#ifndef unsteadyPipeInflowOutflow_H
#define unsteadyPipeInflowOutflow_H

#include "fvMesh.H"
#include "splitCycleFunctions.H"
#include "mathematicalConstants.H"
#include "Function1.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                         Class unsteadyPipeInflowOutflow Declaration
\*---------------------------------------------------------------------------*/

class unsteadyPipeInflowOutflow
{
    // Private data

        //- Description of data_
        scalar Cd_;
        scalar d_;
        scalar flowArea_;

        autoPtr<Function1<scalar>> pInf_;
        autoPtr<Function1<scalar>> tInf_;
        
        scalar pOverTAvg_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        unsteadyPipeInflowOutflow(const unsteadyPipeInflowOutflow&);

        //- Disallow default bitwise assignment
        void operator=(const unsteadyPipeInflowOutflow&);


public:

    // Static data members

    // Constructors

        //- Construct from components
        unsteadyPipeInflowOutflow(const dictionary& dict);


    // Selectors

    //- Destructor
    ~unsteadyPipeInflowOutflow();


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

        scalar pInf(const scalar& theta)
        {
            scalar pinf = pInf_->value(adjustCrankAngle(theta));
            return pinf;
        }

        scalar tInf(const scalar& theta)
        {
            scalar tinf = tInf_->value(adjustCrankAngle(theta));
            return tinf;
        }

        // return the mass flow rate

        scalar flowRate(const scalar& theta, const scalar& pPipe, const scalar& tPipe, const scalar& kPipe, const scalar& RPipe);
        
        scalar pOverT() const
        {
            return pOverTAvg_; 
        }

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
