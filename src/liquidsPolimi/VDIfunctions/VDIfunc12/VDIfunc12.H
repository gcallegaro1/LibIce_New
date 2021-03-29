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
    Foam::VDIfunc12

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

#ifndef VDIfunc12_H
#define VDIfunc12_H

#include "thermophysicalFunction.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class VDIfunc12 Declaration
\*---------------------------------------------------------------------------*/

class VDIfunc12
:
    public thermophysicalFunction
{
    // Private data

        // VDI function sigma coefficients
        scalar a_, b_, c_, d_, e_, Tc_;


public:

    //- Runtime type information
    TypeName("VDIfunc12");


    // Constructors

        //- Construct from components
        VDIfunc12
        (
            const scalar a,	
            const scalar b,	
            const scalar c,	
            const scalar d,
            const scalar e,
            const scalar Tc	
        );

        //- Construct from dictionary
        VDIfunc12(const dictionary& dict);


    // Member Functions

        //- Evaluate the function and return the result
        scalar f(scalar, scalar T) const
        {
	    scalar Tr = min(T, Tc_-0.5)/Tc_;
            //Info << a_ * pow((1.0 - Tr), b_ + c_*Tr + d_*pow(Tr, 2.0) + e_*pow(Tr, 3.0)) << " " << Tc_ << endl;
            return a_ * pow((1.0 - Tr), b_ + c_*Tr + d_*pow(Tr, 2.0) + e_*pow(Tr, 3.0));
        }

        //- Write the function coefficients
        void writeData(Ostream& os) const
        {
            os  << a_ << token::SPACE
                << b_ << token::SPACE
                << c_ << token::SPACE
                << d_ << token::SPACE
                << e_ << token::SPACE
                << Tc_ ;
        }


    // Ostream Operator

        friend Ostream& operator<<(Ostream& os, const VDIfunc12& f)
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
