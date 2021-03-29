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

\*---------------------------------------------------------------------------*/

#include "flameletCombustionLibrary.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(flameletCombustionLibrary, 0);
    defineRunTimeSelectionTable(flameletCombustionLibrary, dictionary);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::flameletCombustionLibrary::flameletCombustionLibrary
(
    dictionary dict, const Time& T
)
:
dict_(dict),
Time_(T),
fuelIndexes_(0),
o2Index_(-1),
n2Index_(-1),
co2Index_(-1),
h2oIndex_(-1),
h2Index_(-1),
coIndex_(-1),

tMinForLibrary_(SMALL),
tMaxForLibrary_(GREAT),

ZMinForLibrary_(SMALL),
ZMaxForLibrary_(GREAT),

tabulateEnthalpy_(false)

{}




// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::flameletCombustionLibrary::~flameletCombustionLibrary()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::flameletCombustionLibrary::setIndexes(const PtrList<volScalarField>& Y, const wordList& fuelNames)
{

    fuelIndexes_.setSize(fuelNames.size(), -1);

    forAll(Y, i)
    {
        forAll(fuelNames, j)
        {
            if(fuelNames[j] == Y[i].name())
            {
                fuelIndexes_[j] = i;
            }
        }
    }

    forAll(fuelIndexes_, i)
    {
        if(fuelIndexes_[i] == -1)
        {
            FatalErrorIn("Species called ") << fuelNames[i] << "not found in mechanism, please check species definition" << abort(FatalError);
        }
    }

    forAll(Y, i)
    {
        if(Y[i].name() == "O2")
        {
            o2Index_ = i;
        }
        if(Y[i].name() == "N2")
        {
            n2Index_ = i;
        }
        if(Y[i].name() == "CO2")
        {
            co2Index_ = i;
        }
        if(Y[i].name() == "H2O")
        {
            h2oIndex_ = i;
        }
        if(Y[i].name() == "H2")
        {
            h2Index_ = i;
        }
        if(Y[i].name() == "CO")
        {
            coIndex_ = i;
        }
    }

    if(o2Index_ == -1)
    {
        FatalErrorIn("O2 not found in mechanism, please check species definition") << abort(FatalError);
    }
    if(n2Index_ == -1)
    {
        FatalErrorIn("N2 not found in mechanism, please check species definition") << abort(FatalError);
    }
    if(co2Index_ == -1)
    {
        FatalErrorIn("CO2 not found in mechanism, please check species definition") << abort(FatalError);
    }
    if(h2oIndex_ == -1)
    {
        FatalErrorIn("H2O not found in mechanism, please check species definition") << abort(FatalError);
    }


}



// ************************************************************************* //
