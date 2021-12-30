/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2020 OpenFOAM Foundation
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
    Foam::distributionModels::NukiyamaTanasawa

Description
    Nukiyama-Tanasawa distributionModel

   \f[
       CDF(x) =
            (1 - exp(-(x/d)^n + (d_0/d)^n)
           /(1 - exp(-(d_1/d)^n + (d_0/d)^n)
   \f]

SourceFiles
    NukiyamaTanasawa.C

\*---------------------------------------------------------------------------*/

#ifndef NukiyamaTanasawa_H
#define NukiyamaTanasawa_H

#include "distributionModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace distributionModels
{

/*---------------------------------------------------------------------------*\
                       Class NukiyamaTanasawa Declaration
\*---------------------------------------------------------------------------*/

class NukiyamaTanasawa
:
    public distributionModel
{
    // Private Data

        //- Distribution minimum
        scalar minValue_;

        //- Distribution maximum
        scalar maxValue_;

        // Model coefficients

            //- Scale parameter
            scalar q_;

            //- Shape parameter
            scalar b_;


public:

    //- Runtime type information
    TypeName("NukiyamaTanasawa");


    // Constructors

        //- Construct from components
        NukiyamaTanasawa(const dictionary& dict, Random& rndGen);

        //- Construct copy
        NukiyamaTanasawa(const NukiyamaTanasawa& p);

        //- Construct and return a clone
        virtual autoPtr<distributionModel> clone() const
        {
            return autoPtr<distributionModel>(new NukiyamaTanasawa(*this));
        }


    //- Destructor
    virtual ~NukiyamaTanasawa();


    // Member Functions

        //- Sample the distributionModel
        virtual scalar sample() const;

        //- Return the minimum value
        virtual scalar minValue() const;

        //- Return the maximum value
        virtual scalar maxValue() const;

        //- Return the mean value
        virtual scalar meanValue() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace distributionModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
