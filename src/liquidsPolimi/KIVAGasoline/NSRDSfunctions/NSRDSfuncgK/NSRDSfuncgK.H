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
    Foam::NSRDSfuncgK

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

#ifndef NSRDSfuncgK_H
#define NSRDSfuncgK_H

#include "thermophysicalFunction.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class NSRDSfuncgK Declaration
\*---------------------------------------------------------------------------*/

class NSRDSfuncgK
:
    public thermophysicalFunction
{
    // Private data

        // NSRDS function 100 coefficients
        scalar a_, b_, c_, d_, e_, f_;
        scalar K[56];


public:

    //- Runtime type information
    TypeName("NSRDSfuncgK");


    // Constructors

        //- Construct from components
        NSRDSfuncgK(scalar a, scalar b, scalar c, scalar d, scalar e, scalar f)
        :
            a_(a),
            b_(b),
            c_(c),
            d_(d),
            e_(e),
            f_(f)
        {}


        //- Construct from null & initialize from table
        NSRDSfuncgK() {
            K[0] = 1.31000e-01;
            K[1] = 1.31000e-01;
            K[2] = 1.31000e-01;
            K[3] = 1.31000e-01;
            K[4] = 1.31000e-01;
            K[5] = 1.31000e-01;
            K[6] = 1.31000e-01;
            K[7] = 1.31000e-01;
            K[8] = 1.31000e-01;
            K[9] = 1.31000e-01;
            K[10] = 1.31000e-01;
            K[11] = 1.31000e-01;
            K[12] = 1.31000e-01;
            K[13] = 1.31000e-01;
            K[14] = 1.31000e-01;
            K[15] = 1.31000e-01;
            K[16] = 1.31000e-01;
            K[17] = 1.31000e-01;
            K[18] = 1.31000e-01;
            K[19] = 1.31000e-01;
            K[20] = 1.31000e-01;
            K[21] = 1.31000e-01;
            K[22] = 1.31000e-01;
            K[23] = 1.29550e-01;
            K[24] = 1.27430e-01;
            K[25] = 1.25310e-01;
            K[26] = 1.23190e-01;
            K[27] = 1.21070e-01;
            K[28] = 1.19040e-01;
            K[29] = 1.17060e-01;
            K[30] = 1.15080e-01;
            K[31] = 1.13100e-01;
            K[32] = 1.11120e-01;
            K[33] = 1.09130e-01;
            K[34] = 1.07130e-01;
            K[35] = 1.05130e-01;
            K[36] = 1.03130e-01;
            K[37] = 1.01130e-01;
            K[38] = 9.93200e-02;
            K[39] = 9.76000e-02;
            K[40] = 9.58800e-02;
            K[41] = 9.41600e-02;
            K[42] = 9.24400e-02;
            K[43] = 9.02700e-02;
            K[44] = 8.78900e-02;
            K[45] = 8.55100e-02;
            K[46] = 8.31300e-02;
            K[47] = 8.07500e-02;
            K[48] = 7.83700e-02;
            K[49] = 7.59900e-02;
            K[50] = 7.36100e-02;
            K[51] = 7.12300e-02;
            K[52] = 6.88500e-02;
            K[53] = 6.64700e-02;
            K[54] = 6.40900e-02;
            K[55] = 6.17100e-02;
	}

    // Member Functions

        //- Evaluate the function and return the result
        scalar f(scalar, scalar T) const
        {
	    scalar K_ = 0.0;
      
	    for(int i=0; i<55; i++){
		   if(T>=10*i && T<10*(i+1)){
		   	K_ = K[i]+(T-10*i)*(K[i+1]-K[i])/10;
		   	break;
			}
		   }
	    return K_;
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

        friend Ostream& operator<<(Ostream& os, const NSRDSfuncgK& f)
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
