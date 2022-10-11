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
    gasExchangeSystem

Description
    base class for phenomenological soot modelling

\*---------------------------------------------------------------------------*/

#ifndef gasExchangeSystem_H
#define gasExchangeSystem_H

#include "autoPtr.H"
#include "runTimeSelectionTables.H"
#include "psiReactionThermo.H"
#include "freePistonLinearGenerator.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                           Class gasExchangeSystem Declaration
\*---------------------------------------------------------------------------*/

class gasExchangeSystem
{

protected:

        const psiReactionThermo& psiReactionThermo_;
        const freePistonLinearGenerator& engineTime_;

        volVectorField sMom_;
        volScalarField sMass_;
        volScalarField sH_;
        PtrList<volScalarField> sYi_;
        PtrList<volScalarField> sYti_;


public:

    //- Runtime type information
        TypeName("gasExchangeSystem");


        declareRunTimeSelectionTable
        (
            autoPtr,
            gasExchangeSystem,
            dictionary,
            (
                const dictionary& dict,
                const psiReactionThermo& ct,
                const freePistonLinearGenerator& engineDB
            ),
            (dict, ct, engineDB)
        );

    // Constructors

        //- Construct from components
        gasExchangeSystem
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const freePistonLinearGenerator& engineDB
        );

    // Selector

        static autoPtr<gasExchangeSystem> New
        (
            const psiReactionThermo& ct,
            const freePistonLinearGenerator& engineDB
        );

    // Destructor

        virtual ~gasExchangeSystem();

    // Member Functions

        //- calculate the soot
        virtual void update() = 0;

        inline const volVectorField& sMom() const
        {
            return sMom_;
        }

        inline volVectorField& sMom()
        {
            return sMom_;
        }

        inline const volScalarField& sMass() const
        {
            return sMass_;
        }

        inline volScalarField& sMass()
        {
            return sMass_;
        }

        inline const volScalarField& sH() const
        {
            return sH_;
        }

        inline volScalarField& sH()
        {
            return sH_;
        }

        inline const PtrList<volScalarField>& sYi() const
        {
            return sYi_;
        }

        inline PtrList<volScalarField>& sYi()
        {
            return sYi_;
        }

        inline const PtrList<volScalarField>& sYti() const
        {
            return sYti_;
        }

        inline PtrList<volScalarField>& sYti()
        {
            return sYti_;
        }
        
        virtual scalar pOverT() const = 0;
        
        virtual bool fuelInjection() const
        {
            return false;
        }
        
        virtual void setInjectionTime(const scalar) const
        {
            // do nothing
        }
        
        virtual void reset()
        {
            // do nothing
            // reset parameters for the next cycle
        }
        
        
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

