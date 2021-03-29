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

#include "progressVariable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(progressVariable, 0);
    defineRunTimeSelectionTable(progressVariable, dictionary);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::progressVariable::progressVariable
(
    const PtrList<volScalarField>& Y,
    const PtrList<gasHThermoPhysics>& speciesData,
            const volScalarField& T,
    dictionary dict
)
:
indexes_(0),
coeffs_(0),
Y_(Y),
T_(T),
speciesData_(speciesData),
dict_(dict)
{}




// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::progressVariable::~progressVariable()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //


Foam::scalar Foam::progressVariable::compute(label celli) const
{
    scalar c = 0;
    forAll(indexes_, i)
    {
        c += coeffs_[i]*Y_[indexes_[i]][celli];
    }
    return c;
}


void Foam::progressVariable::normalize(scalarField& c) const
{
    scalar maxc = max(c);
    
    //Info << "normalizing c, min = " << min(c) << ", max = " << max(c) << ", t = 0: " << c[0] << ", t end: " << c[c.size()-1] << endl;
    
    c /= (maxc + SMALL) ;
}

// * * * * * * * * * * * * * * Friend Functions  * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * Friend Operators * * * * * * * * * * * * * * //


// ************************************************************************* //
