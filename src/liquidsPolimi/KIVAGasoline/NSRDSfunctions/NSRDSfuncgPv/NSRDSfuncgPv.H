/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 1991-2009 OpenCFD Ltd.
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM; if not, write to the Free Software Foundation,
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

Class
    Foam::NSRDSfuncgPv

Description
    NSRDS function number 101

    Source:
    @verbatim
                      NSRDS - AICHE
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
    @endverbatim

\*---------------------------------------------------------------------------*/

#ifndef NSRDSfuncgPv_H
#define NSRDSfuncgPv_H

#include "thermophysicalFunction.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class NSRDSfuncgPv Declaration
\*---------------------------------------------------------------------------*/

class NSRDSfuncgPv
:
    public thermophysicalFunction
{
    // Private data

        // NSRDS function 101 coefficients
        scalar a_, b_, c_, d_, e_;
        scalar pv[56];


public:

    //- Runtime type information
    TypeName("NSRDSfuncgPv");


    // Constructors

        //- Construct from components
        NSRDSfuncgPv(scalar a, scalar b, scalar c, scalar d, scalar e)
        :
            a_(a),
            b_(b),
            c_(c),
            d_(d),
            e_(e)
        {}

        //- Construct from null & initialize from table
        NSRDSfuncgPv() {
            pv[0] = 0.00000e+00;
            pv[1] = 0.00000e+00;
            pv[2] = 0.00000e+00;
            pv[3] = 0.00000e+00;
            pv[4] = 0.00000e+00;
            pv[5] = 0.00000e+00;
            pv[6] = 0.00000e+00;
            pv[7] = 0.00000e+00;
            pv[8] = 0.00000e+00;
            pv[9] = 0.00000e+00;
            pv[10] = 0.00000e+00;
            pv[11] = 0.00000e+00;
            pv[12] = 0.00000e+00;
            pv[13] = 0.00000e+00;
            pv[14] = 0.00000e+00;
            pv[15] = 0.00000e+00;
            pv[16] = 0.00000e+00;
            pv[17] = 0.00000e+00;
            pv[18] = 0.00000e+00;
            pv[19] = 0.00000e+00;
            pv[20] = 9.60000e+01;
            pv[21] = 2.10000e+02;
            pv[22] = 4.50000e+02;
            pv[23] = 9.40000e+02;
            pv[24] = 1.78000e+03;
            pv[25] = 3.27000e+03;
            pv[26] = 5.53000e+03;
            pv[27] = 9.00000e+03;
            pv[28] = 1.48000e+04;
            pv[29] = 2.25000e+04;
            pv[30] = 3.48000e+04;
            pv[31] = 5.10000e+04;
            pv[32] = 7.10000e+04;
            pv[33] = 9.90000e+04;
            pv[34] = 1.38000e+05;
            pv[35] = 1.84000e+05;
            pv[36] = 2.43000e+05;
            pv[37] = 3.15000e+05;
            pv[38] = 4.00000e+05;
            pv[39] = 5.05000e+05;
            pv[40] = 6.30000e+05;
            pv[41] = 7.70000e+05;
            pv[42] = 9.20000e+05;
            pv[43] = 1.11000e+06;
            pv[44] = 1.35000e+06;
            pv[45] = 1.63000e+06;
            pv[46] = 1.91000e+06;
            pv[47] = 2.27000e+06;
            pv[48] = 2.66000e+06;
            pv[49] = 3.09000e+06;
            pv[50] = 3.52000e+06;
            pv[51] = 4.10000e+06;
            pv[52] = 4.70000e+06;
            pv[53] = 5.40000e+06;
            pv[54] = 6.05000e+06;
            pv[55] = 6.80000e+06;
	}

    // Member Functions

        //- Evaluate the function and return the result
        scalar f(scalar, scalar T) const
        {
	    scalar pv_ = 0.0;
      
	    for(int i=0; i<55; i++){
		   if(T>=10*i && T<10*(i+1)){
		   	pv_ = pv[i]+(T-10*i)*(pv[i+1]-pv[i])/10;
		   	break;
			}
		   }
	    return pv_;
        }


        //- Write the function coefficients
        void writeData(Ostream& os) const
        {
            os  << a_ << token::SPACE
                << b_ << token::SPACE
                << c_ << token::SPACE
                << d_ << token::SPACE
                << e_;
        }


    // Ostream Operator

        friend Ostream& operator<<(Ostream& os, const NSRDSfuncgPv& f)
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
