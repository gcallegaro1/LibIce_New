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

Class
    Foam::VDIfunc13

Description
    VDI function number 101

    Source:
    \verbatim
                      VDI - AICHE
                 Data Compilation Tables
                    of Properties of
                     Pure Compounds

        Design Institute for Physical Property Data
          American Institute of Chemical Engineers
                  345 East 47th Street
                New York, New York 10017

         National Standard Reference Data System
         American Institute of Chemical Engineers

          T.E. Daubert       -       R.P. Danner

            Department of Chemical Engineering
            The Pennsylvania State University
                University Park, PA 16802
    \endverbatim

\*---------------------------------------------------------------------------*/

#ifndef VDIfunc13_H
#define VDIfunc13_H

#include "thermophysicalFunction.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace thermophysicalFunctions
{

/*---------------------------------------------------------------------------*\
                           Class VDIfunc13 Declaration
\*---------------------------------------------------------------------------*/

class VDIfunc13
:
    public thermophysicalFunction
{
    // Private data

        // VDI function sigma coefficients
        scalar a_, b_, c_, d_, e_, href_;


public:

    //- Runtime type information
    TypeName("VDIfunc13");


    // Constructors

        //- Construct from components
        VDIfunc13
        (
            const scalar a,	
            const scalar b,	
            const scalar c,	
            const scalar d,
            const scalar e,
            const scalar href
        );

        //- Construct from dictionary
        VDIfunc13(const dictionary& dict);


    // Member Functions

        //- Evaluate the function and return the result
        scalar f(scalar, scalar T) const
        {
	   
            scalar Tlref = 298.15;
            return a_*T + 0.5*b_*pow(T,2.0) + 1.0/3.0 * c_*pow(T,3.0)+ 0.25 * d_*pow(T,4.0) - e_*pow(T, -1.0) - (a_*Tlref + 0.5*b_*pow(Tlref,2.0) + 1.0/3.0 * c_*pow(Tlref,3.0)+ 0.25 * d_*pow(Tlref,4.0) - e_*pow(Tlref, -1.0)) + href_;
        }

        using thermophysicalFunction::write;

        //- Write the function coefficients
        virtual void write(Ostream& os) const;
        
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace thermophysicalFunctions
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
