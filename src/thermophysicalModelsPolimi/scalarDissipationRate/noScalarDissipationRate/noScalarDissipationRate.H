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
    Foam::scalarDissipationRateModels::noScalarDissipationRate

Description
    Scalar dissipation rate obtained from noScalarDissipationRate' correlation.

SourceFiles
    noScalarDissipationRate.C

\*---------------------------------------------------------------------------*/

#ifndef noScalarDissipationRate_H
#define noScalarDissipationRate_H

#include "scalarDissipationRate.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace scalarDissipationRateModels
{

/*---------------------------------------------------------------------------*\
                           Class noScalarDissipationRate Declaration
\*---------------------------------------------------------------------------*/

class noScalarDissipationRate
:
    public scalarDissipationRate
{
    // Private Data


        //- Construct as copy (not implemented)
        noScalarDissipationRate(const noScalarDissipationRate&);

        void operator=(const noScalarDissipationRate&);


public:

    //- Runtime type information
    TypeName("off");

    // Constructors

        //- Construct from dictionary and hhuCombustionThermo
        noScalarDissipationRate
        (
            const volScalarField& Imarker,
            const volScalarField& rho,
            const volScalarField& Z,
            const volScalarField& Z2,
            const volScalarField& ChiAvg,
            const volVectorField& U,
            const scalar& stoichiometricMixtureFraction,
            const Time& runTime,
            dictionary dict
        );


    //- Destructor
    virtual ~noScalarDissipationRate();


    // Member functions

    void computeChiSt(){};

    // computation of mean scalar dissipation rate in
    scalar ChiStMean(const volScalarField& ChiSt) const;

    // computation of mean scalar dissipation rate in
    scalar ChiStMean(const volScalarField& ChiSt, const boolList&) const;

    // returns the scalar dissipation rate distribution as a function of the mixture fraction
    scalarField ChiZ(const scalarField& Z, const scalar& chiZst) const;

    // compute the denominator to estimate stoichiometric scalarDissipationRate
    scalar denominatorForChiMean(const label& celli) const;

    // compute the denominator to estimate stoichiometric scalarDissipationRate
    void computeFz(){}; 

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End scalarDissipationRateModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
