/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 1991-2005 OpenCFD Ltd.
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
    heatRelease

Description
    base class for phenomenological soot modelling

\*---------------------------------------------------------------------------*/

#ifndef heatRelease_H
#define heatRelease_H

#include "autoPtr.H"
#include "runTimeSelectionTables.H"
#include "psiReactionThermo.H"
#include "engineTime.H"
#include "thermoPhysicsTypes.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                           Class heatRelease Declaration
\*---------------------------------------------------------------------------*/

class heatRelease
{

protected:

        const psiReactionThermo& psiReactionThermo_;
        const engineTime& engineTime_;
        const fvMesh& mesh_;

        volScalarField qComb_;
        volScalarField rrFuel_;
        volScalarField rrAir_;
        volScalarField rrProducts_;
        
        
        scalar stoichiometricMixtureFraction_;

public:

    //- Runtime type information
        TypeName("heatRelease");


        declareRunTimeSelectionTable
        (
            autoPtr,
            heatRelease,
            dictionary,
            (
                const dictionary& dict,
                const psiReactionThermo& ct,
                const engineTime& engineDB,
                const scalar& stoichiometricMixtureFraction
            ),
            (dict, ct, engineDB, stoichiometricMixtureFraction)
        );

    // Constructors

        //- Construct from components
        heatRelease
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const engineTime& engineDB,
            const scalar& stoichiometricMixtureFraction
        );

    // Selector

        static autoPtr<heatRelease> New
        (
            const psiReactionThermo& ct,
            const engineTime& engineDB,
            const scalar& stoichiometricMixtureFraction
        );

    // Destructor

        virtual ~heatRelease();

    // Member Functions

        scalar adjustCrankAngle(const scalar&) const;

        //- calculate the soot
        virtual void update(const PtrList<gasHThermoPhysics>& thermoData) = 0;

        inline volScalarField& qComb()
        {
            return qComb_;
        }

        inline volScalarField& rrFuel()
        {
            return rrFuel_;
        }

        inline volScalarField& rrAir()
        {
            return rrAir_;
        }

        inline volScalarField& rrProducts()
        {
            return rrProducts_;
        }
        
        virtual void setIgnitionTime(const scalar) = 0;
        virtual void unsetIgnition() = 0;
        
        virtual scalar combustionDuration() const = 0;
        
        virtual bool ignitionTime() const = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
