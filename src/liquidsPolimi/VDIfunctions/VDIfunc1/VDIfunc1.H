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
    Foam::VDIfunc1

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

#ifndef VDIfunc1_H
#define VDIfunc1_H

#include "thermophysicalFunction.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class VDIfunc1 Declaration
\*---------------------------------------------------------------------------*/

class VDIfunc1
:
    public thermophysicalFunction
{
    // Private data

        // VDI function 101 coefficients
        scalar a_, b_, c_, d_, Tc_, pc_;


public:

    //- Runtime type information
    TypeName("VDIfunc1");


    // Constructors

        //- Construct from components
        VDIfunc1
        (
            const scalar a,
            const scalar b,
            const scalar c,
            const scalar d,
            const scalar Tc,
            const scalar pc
        );

        //- Construct from dictionary
        VDIfunc1(const dictionary& dict);


    // Member Functions

        //- Evaluate the function and return the result
        scalar f(scalar, scalar T) const
        {
            scalar Tr=min(T,Tc_)/Tc_;
	    //Info << T << " " << Tc_ << " " << pc_ << " " << Tr << endl;
            return pc_*exp(1.0/Tr*(a_*(1.0-Tr) + b_*pow((1.0-Tr),1.5) + c_*pow((1.0-Tr),3.0) + d_*pow((1.0-Tr),6.0)));
        }

        //- Write the function coefficients
        void writeData(Ostream& os) const
        {
            os  << a_ << token::SPACE
                << b_ << token::SPACE
                << c_ << token::SPACE
                << d_ << token::SPACE
                << Tc_ << token::SPACE
                << pc_;
        }


    // Ostream Operator

        friend Ostream& operator<<(Ostream& os, const VDIfunc1& f)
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
