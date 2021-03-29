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
    Foam::flameletCombustionModel

Description

SourceFiles
    flameletCombustionModelI.H
    flameletCombustionModel.C

\*---------------------------------------------------------------------------*/

#ifndef flameletList_H
#define flameletList_H

#include "runTimeSelectionTables.H"
#include "volFieldsFwd.H"
#include "regionModel.H"
#include "psiReactionThermo.H"
#include "thermoPhysicsTypes.H"
#include "multiComponentMixture.H"


#include "flameletCombustionLibrary.H"
#include "flameletCombustionModel.H"

#include "PtrList.H"
#include "pdfFunctions.H"
#include "interpolateXY.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward declaration of classes
class fvMesh;
class Time;
class scalarDissipationRate;
class flameletInteractionModel;

typedef regionModels::flameletCombustionModels::flameletCombustionModel flameletCombustionModelType;

class flameletList
:
    public PtrList<autoPtr<flameletCombustionModelType> >
{

private:

    scalar nFlamelets_;

    class interpolationFunction
    {
        protected:

        const scalarField& zInterp_;
        const scalarField& fInterp_;
        scalar alpha_;
        scalar beta_;

        public:

            interpolationFunction(const scalarField& zInterp, const scalarField& fInterp, scalar alpha, scalar beta)
            :
            zInterp_(zInterp),
            fInterp_(fInterp),
            alpha_(alpha),
            beta_(beta)
            {}

            void setAlphaAndBeta(scalar alpha, scalar beta)
            {
                alpha_ = alpha;
                beta_ = beta;
            }

            scalar func(scalar z)
            {
                return pdf(alpha_, beta_, z)*interpolateXY(z, zInterp_, fInterp_);
            }


    };

    class interpolationFunctionDerived
    :
    public interpolationFunction
    {
        public:

            interpolationFunctionDerived(const scalarField& zInterp, const scalarField& fInterp, scalar alpha, scalar beta)
            :
            interpolationFunction(zInterp, fInterp, alpha, beta)
            {}

            scalar func(scalar z)
            {
                return pdf(alpha_, beta_, z)*interpolateXY(z, zInterp_, fInterp_);
            }

    };

    PtrList<interpolationFunctionDerived> fFlamelets_;

protected:

public:

    enum functionParameters {fuelf, COf, CO2f, H2Of, O2f, N2f, H2f, fvf, sootf, Npf, RRNOf, RRNO2f, RRN2Of, Zf, selff,  END_};

    // construct from number of flamelets
    flameletList
    (
        const label nFlamelets,
        const fvMesh& mesh,
        const scalar& pAv,
        const scalar& dpdtAv,
        const PtrList<autoPtr<scalarDissipationRate> >& sdrs,
        const autoPtr<flameletCombustionLibrary>& fcl
    );

    void updateChemicalCompositionVirtualFuel
    (
        const PtrList<volScalarField>& If,
        const volScalarField& Z,
        const volScalarField& Z2,
        const volScalarField& alpha,
        const volScalarField& beta,
        PtrList<volScalarField>& Y,
        PtrList<volScalarField>& Youtput,
        volScalarField& soot,
        volScalarField& nsoot,
        volScalarField& fv,
        const wordList& speciesToIntegrate,
        const word& fuelName,
        const scalar& cFuel,
        const scalar& hFuel,
        const scalar& oFuel,
        const scalar& nFuel,
        const scalar& stoichiometricMixtureFraction,
        volScalarField& RRNO,
        volScalarField& RRNO2,
        volScalarField& RRN2O,
        const boolList& activeFlamelets
    );

    scalar fInterp(scalar z);

};



}

#endif
