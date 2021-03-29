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
    Foam::scalarDissipationRateModels::domainAveraged

Description
    Scalar dissipation rate obtained from domainAveraged' correlation.

SourceFiles
    domainAveraged.C

\*---------------------------------------------------------------------------*/

#ifndef domainAveraged_H
#define domainAveraged_H

#include "scalarDissipationRate.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace scalarDissipationRateModels
{

/*---------------------------------------------------------------------------*\
                           Class domainAveraged Declaration
\*---------------------------------------------------------------------------*/

class domainAveraged
:
    public scalarDissipationRate
{
    // Private Data

        dictionary coeffsDict_;


        scalarField zValuesForChi_;
        mutable scalarField ChiValues_;

        mutable scalarField zEffectiveValuesForChi_;
        mutable scalarField ChiEffectiveValues_;

        scalarField fz_;


        //- Construct as copy (not implemented)
        domainAveraged(const domainAveraged&);

        void operator=(const domainAveraged&);

        scalar fz(scalar z) const;


public:

    //- Runtime type information
    TypeName("domainAveraged");

    // Constructors

        //- Construct from dictionary and hhuCombustionThermo
        domainAveraged
        (
            const volScalarField& Imarker,
            const volScalarField& rho,
            const volScalarField& Z,
            const volScalarField& Z2,
            const volScalarField& ChiAvg,
            const volScalarField& alpha,
            const volScalarField& beta,
            volScalarField& XSt,
            const volVectorField& U,
            const scalar& stoichiometricMixtureFraction,
            const Time& runTime,
            dictionary dict
        );


    //- Destructor
    virtual ~domainAveraged();


    // Member functions

    //
//    void computeChiSt();

    // computation of mean scalar dissipation rate in
    scalar ChiStMean(const volScalarField& ChiSt) const;

    // computation of mean scalar dissipation rate in
    scalar ChiStMean(const volScalarField& ChiSt, const boolList& sprayCells) const;

    // returns the scalar dissipation rate distribution as a function of the mixture fraction
    scalarField ChiZ(const scalarField& Z, const scalar& chiZst) const;

    // compute the denominator to estimate stoichiometric scalarDissipationRate
//    scalar denominatorForChiMean(const label& celli) const;
    scalar denominatorForChiMean(scalar alpha, scalar beta) const;

    // compute the denominator to estimate stoichiometric scalarDissipationRate
    void computeFz();

    void computeChiSt();


};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End scalarDissipationRateModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
