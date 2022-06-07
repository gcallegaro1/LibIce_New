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

\*---------------------------------------------------------------------------*/

#include "LeFunctions.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

scalar F11(const scalar& a, const scalar& b, const scalar& z)
{
    label k = 1;

    scalar result = 1.0;
	scalar oldResult = 0.0;
	float smallVal = 0.0000000001;
	float diff = 0.0000000001;
	
	scalar risFact_a = 1.0;
	scalar risFact_b = 1.0;

	do 
	{
		oldResult = result;

		risFact_a *= a + k - 1.0;
		risFact_b *= b + k - 1.0;
		scalar factK = gammaFunction(k + 1.0);

 		result += 	(risFact_a * pow(z,k)) 
						/ 
					((risFact_b * factK) + SMALL);

		diff = mag(result - oldResult);
//		Info << "k = " << k << endl;
		k++;

//		Info << "oldResult = " << oldResult << ", result = " << result << ", diff = " << diff << ", risFact_a = " << risFact_a << ", risFact_b = " << risFact_b << endl;	//DA TOGLIERE!!
//		Info << "z^k = " << pow(z,k) << ", factK = " << factK << endl;	//DA TOGLIERE!!
 	}
	while (diff > smallVal);

    return result;
}

scalar kummerU(const scalar& a, const scalar& b, const scalar& z)
{
    scalar U = 0.0;
	scalar arg1 = a - b + 1.0;
	scalar arg2 = 2.0 - b;
	scalar exp1 = 1.0 - b;

	U = constant::mathematical::pi 
			* 
		( (F11(a,b,z) / ((gammaFunction(b) * gammaFunction(arg1)) + SMALL)) - (pow(z,exp1) * F11(arg1,arg2,z) / ((gammaFunction(arg2) * gammaFunction(a)) + SMALL)) )
			/ 
		(sin(constant::mathematical::pi * b) + SMALL);

    return U;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// ************************************************************************* //
