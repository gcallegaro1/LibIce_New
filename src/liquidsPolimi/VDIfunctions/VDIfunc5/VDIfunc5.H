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
    Foam::VDIfunc5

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

#ifndef VDIfunc5_H
#define VDIfunc5_H

#include "thermophysicalFunction.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class VDIfunc5 Declaration
\*---------------------------------------------------------------------------*/

class VDIfunc5
:
    public thermophysicalFunction
{
    // Private data

        // VDI function 101 coefficients
        scalar a_, b_, c_, d_;


public:

    //- Runtime type information
    TypeName("VDIfunc5");


    // Constructors

        //- Construct from components
        VDIfunc5
        (
            const scalar a,	// Tc
            const scalar b,	// pc
            const scalar c,	// acentric
            const scalar d	// molar mass
        );

        //- Construct from dictionary
        VDIfunc5(const dictionary& dict);


    // Member Functions

        //- Evaluate the function and return the result
        scalar f(scalar, scalar T) const
        {
            scalar Tr=min(T, a_)/a_;
            scalar f0=0.1445-0.33/Tr-0.1385/pow(Tr,2.0)-0.0121/pow(Tr,3.0)-0.000607/pow(Tr,8.0);
            scalar f1=0.0637+0.331/pow(Tr,2.0)-0.423/pow(Tr,3.0)-0.008/pow(Tr,8.0);

            return (8.3143*a_/b_*(f0+c_*f1))/d_;
        }

        //- Write the function coefficients
        void writeData(Ostream& os) const
        {
            os  << a_ << token::SPACE
                << b_ << token::SPACE
                << c_ << token::SPACE
                << d_ ;
        }


    // Ostream Operator

        friend Ostream& operator<<(Ostream& os, const VDIfunc5& f)
        {
            f.writeData(os);
            return os;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
