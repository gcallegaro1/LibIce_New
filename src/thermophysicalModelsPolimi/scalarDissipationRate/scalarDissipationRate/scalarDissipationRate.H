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

Namespace
    Foam::scalarDissipationRate

Description
    Namespace for scalar dissipation rate models


Class
    Foam::scalarDissipationRate

Description
    Abstract class for computation of scalar dissipation rate for the RIF combustion model

SourceFiles
    scalarDissipationRate.C
    scalarDissipationRateNew.C

\*---------------------------------------------------------------------------*/

#ifndef scalarDissipationRate_H
#define scalarDissipationRate_H

#include "psiReactionThermo.H"
#include "autoPtr.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class scalarDissipationRate Declaration
\*---------------------------------------------------------------------------*/

class scalarDissipationRate
{

protected:

    // Protected data

        const volScalarField& Imarker_;
        const volScalarField& rho_;
        const volScalarField& Z_;
        const volScalarField& Z2_;
        const volScalarField& ChiAvg_;

        const volScalarField& alpha_;
        const volScalarField& beta_;

        const volVectorField& U_;

        const scalar& stoichiometricMixtureFraction_;

        const Time& runTime_;
        dictionary dict_;

        volScalarField& XSt_;



private:

    // Private Member Functions

        //- Construct as copy (not implemented)
        scalarDissipationRate(const scalarDissipationRate&);
        void operator=(const scalarDissipationRate&);


public:

    //- Runtime type information
    TypeName("scalarDissipationRate");


    // Declare run-time constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            scalarDissipationRate,
            dictionary,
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
            ),
            (Imarker, rho, Z, Z2, ChiAvg, alpha, beta, XSt, U, stoichiometricMixtureFraction, runTime, dict)
        );


    // Constructors

        //- Construct from dictionary and hhuCombustionThermo
        scalarDissipationRate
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


    // Selector

        static autoPtr<scalarDissipationRate> New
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
    virtual ~scalarDissipationRate();


    // Member functions

    // 
    const volScalarField& ChiSt()
    {
        return XSt_;
    }

    // 
//    virtual void computeChiSt() = 0 ;

    // computation of mean scalar dissipation rate in
    virtual scalar ChiStMean(const volScalarField& ChiSt) const = 0;

    // computation of mean scalar dissipation rate in
    virtual scalar ChiStMean(const volScalarField& ChiSt, const boolList& sprayCells) const = 0;

    // returns the scalar dissipation rate distribution as a function of the mixture fraction
    virtual scalarField ChiZ(const scalarField& Z, const scalar& chiZst) const = 0;

    // compute the denominator to estimate stoichiometric scalarDissipationRate
//    virtual scalar denominatorForChiMean(const label& celli) const = 0;
    virtual scalar denominatorForChiMean(scalar alpha, scalar beta) const = 0;
    
    // compute the function in the z space
    virtual void computeFz() = 0;
    
    virtual void computeChiSt() = 0;
    
    virtual scalar stoichiometricMixtureFraction()
    {
        return stoichiometricMixtureFraction_;
    }

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
