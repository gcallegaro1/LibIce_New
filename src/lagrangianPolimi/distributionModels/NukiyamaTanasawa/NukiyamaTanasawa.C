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

\*---------------------------------------------------------------------------*/

#include "NukiyamaTanasawa.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace distributionModels
{
    defineTypeNameAndDebug(NukiyamaTanasawa, 0);
    addToRunTimeSelectionTable(distributionModel, NukiyamaTanasawa, dictionary);
}
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::distributionModels::NukiyamaTanasawa::NukiyamaTanasawa
(
    const dictionary& dict,
    Random& rndGen
)
:
    distributionModel(typeName, dict, rndGen),
    minValue_(distributionModelDict_.template lookup<scalar>("minValue")),
    maxValue_(distributionModelDict_.template lookup<scalar>("maxValue")),
    q_(distributionModelDict_.template lookup<scalar>("q")),
    b_(distributionModelDict_.template lookup<scalar>("b"))
{
    check();
    info();
}


Foam::distributionModels::NukiyamaTanasawa::NukiyamaTanasawa(const NukiyamaTanasawa& p)
:
    distributionModel(p),
    minValue_(p.minValue_),
    maxValue_(p.maxValue_),
    q_(p.q_),
    b_(p.b_)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::distributionModels::NukiyamaTanasawa::~NukiyamaTanasawa()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::distributionModels::NukiyamaTanasawa::sample() const
{
    
    //const scalar minCPF = minValue_ / (q_ * b_ * pow(minValue_, q_) + 1.0) * exp(-b_ * pow(minValue_, q_) + log(sqr(minValue_)));
  //  const scalar maxCPF = maxValue_ / (q_ * b_ * pow(maxValue_, q_) + 1.0) * exp(-b_ * pow(maxValue_, q_) + log(sqr(maxValue_)));
    const scalar minMu = b_ * pow(minValue_, q_);
    const scalar maxMu = b_ * pow(maxValue_, q_);
    const scalar minCPF = incGammaRatio_P(3.0/q_, minMu);
    const scalar maxCPF = incGammaRatio_P(3.0/q_, maxMu);
    
    const scalar y = rndGen_.sample01<scalar>();
    scalar CPF = y * (maxCPF - minCPF) + minCPF;
    
    scalar mu = invIncGamma(3.0/q_, CPF);
    
    scalar x = pow(mu / b_, 1.0/q_);
    /*scalar upper = maxValue_;
    scalar lower = minValue_;
    scalar cur = 0.5 * (upper + lower);
    scalar ycur = cur / (q_ * b_ * pow(cur, q_) + 1.0) * exp(-b_ * pow(cur, q_) + log(sqr(cur))); 
    scalar aTol = 1.0e-6;
    while (abs(ycur - CPF)/CPF > aTol)
    {
        cur = 0.5 * (upper + lower);
        ycur = cur / (q_ * b_ * pow(cur, q_) + 1.0) * exp(-b_ * pow(cur, q_) + log(sqr(cur)));
        if (ycur > CPF)
        {
            upper = cur;
        }
        else
        {
            lower = cur;
        }
    }*/
   // x = x *1.0e-6;
    //Info << "minCPF = " << minCPF << endl;
    //Info << "maxCPF = " << maxCPF << endl;
   // Info << "x = " << x << endl;
    return x;
}


Foam::scalar Foam::distributionModels::NukiyamaTanasawa::minValue() const
{
    return minValue_;
}


Foam::scalar Foam::distributionModels::NukiyamaTanasawa::maxValue() const
{
    return maxValue_;
}


Foam::scalar Foam::distributionModels::NukiyamaTanasawa::meanValue() const
{
    return 0;
}


// ************************************************************************* //
