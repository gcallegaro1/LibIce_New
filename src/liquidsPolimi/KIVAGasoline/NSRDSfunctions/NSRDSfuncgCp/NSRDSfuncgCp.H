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
    Foam::NSRDSfuncgCp

Description
    NSRDS function number 100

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

#ifndef NSRDSfuncgCp_H
#define NSRDSfuncgCp_H

#include "thermophysicalFunction.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class NSRDSfuncgCp Declaration
\*---------------------------------------------------------------------------*/

class NSRDSfuncgCp
:
    public thermophysicalFunction
{
    // Private data

        // NSRDS function 100 coefficients
        scalar a_, b_, c_, d_, e_, f_;
        scalar cp[50];


public:

    //- Runtime type information
    TypeName("NSRDSfuncgCp");


    // Constructors

        //- Construct from components
        NSRDSfuncgCp(scalar a, scalar b, scalar c, scalar d, scalar e, scalar f)
        :
            a_(a),
            b_(b),
            c_(c),
            d_(d),
            e_(e),
            f_(f)
        {}


        //- Construct from null & initialize from table
        NSRDSfuncgCp() {
        // cp starts from 50 K, ends at 4950 K with temperature interval 100 K     
            cp[0] = 9.52081e+02;
            cp[1] = 9.52081e+02;
            cp[2] = 1.45932e+03;
            cp[3] = 1.89346e+03;
            cp[4] = 2.32575e+03;
            cp[5] = 2.70968e+03;
            cp[6] = 3.03787e+03;
            cp[7] = 3.31918e+03;
            cp[8] = 3.50745e+03;
            cp[9] = 3.72784e+03;
            cp[10] = 3.87330e+03;
            cp[11] = 4.02355e+03;
            cp[12] = 4.17343e+03;
            cp[13] = 4.24394e+03;
            cp[14] = 4.35875e+03;
            cp[15] = 4.35875e+03;
            cp[16] = 4.35875e+03;
            cp[17] = 4.35875e+03;
            cp[18] = 4.35875e+03;
            cp[19] = 4.35875e+03;
            cp[20] = 4.35875e+03;
            cp[21] = 4.35875e+03;
            cp[22] = 4.35875e+03;
            cp[23] = 4.35875e+03;
            cp[24] = 4.35875e+03;
            cp[25] = 4.35875e+03;
            cp[26] = 4.35875e+03;
            cp[27] = 4.35875e+03;
            cp[28] = 4.35875e+03;
            cp[29] = 4.35875e+03;
            cp[30] = 4.35875e+03;
            cp[31] = 4.35875e+03;
            cp[32] = 4.35875e+03;
            cp[33] = 4.35875e+03;
            cp[34] = 4.35875e+03;
            cp[35] = 4.35875e+03;
            cp[36] = 4.35875e+03;
            cp[37] = 4.35875e+03;
            cp[38] = 4.35875e+03;
            cp[39] = 4.35875e+03;
            cp[40] = 4.35875e+03;
            cp[41] = 4.35875e+03;
            cp[42] = 4.35875e+03;
            cp[43] = 4.35875e+03;
            cp[44] = 4.35875e+03;
            cp[45] = 4.35875e+03;
            cp[46] = 4.35875e+03;
            cp[47] = 4.35875e+03;
            cp[48] = 4.35875e+03;
            cp[49] = 4.35875e+03;
	}

    // Member Functions

        //- Evaluate the function and return the result
        scalar f(scalar, scalar T) const
        {
	    scalar cp_ = 0.0;
      
	    for(int i=0; i<49; i++){
		   if(T>=100*i+50 && T<100*(i+1)+50){
		   	cp_ = cp[i]+(T-100*i-50)*(cp[i+1]-cp[i])/100;
		   	break;
			}
		   }
	    return cp_;
        }


        //- Write the function coefficients
        void writeData(Ostream& os) const
        {
            os  << a_ << token::SPACE
                << b_ << token::SPACE
                << c_ << token::SPACE
                << d_ << token::SPACE
                << e_ << token::SPACE
                << f_;
        }


    // Ostream Operator

        friend Ostream& operator<<(Ostream& os, const NSRDSfuncgCp& f)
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
