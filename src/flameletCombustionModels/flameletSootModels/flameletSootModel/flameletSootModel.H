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
    flameletSootModel

Description
    base class for phenomenological soot modelling

\*---------------------------------------------------------------------------*/

#ifndef flameletSootModel_H
#define flameletSootModel_H

#include "autoPtr.H"
#include "runTimeSelectionTables.H"
#include "psiReactionThermo.H"
#include "fvm.H"
#include "volFields.H"
#include "fvc.H"
#include "fvMatrices.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                           Class flameletSootModel Declaration
\*---------------------------------------------------------------------------*/

class flameletSootModel
{

protected:

        const psiReactionThermo& psiReactionThermo_;
        const volScalarField& rho_;
        const volScalarField& Chi_;

        // soot mass fraction
        volScalarField soot_;
	
	// particle density [particles/m3]
        volScalarField nsoot_;

        // soot volume fraction [m3/m3]
        // volScalarField fv_;
        volScalarField fv_;

        volScalarField sootRR_;
        volScalarField rhosFvRR_;
        volScalarField cNpRR_;
               

public:

    //- Runtime type information
        TypeName("flameletSootModel");

        declareRunTimeSelectionTable
        (
            autoPtr,
            flameletSootModel,
            dictionary,
            (
                const dictionary& dict,
                const psiReactionThermo& ct,
                const volScalarField& rho,
                const volScalarField& Chi
            ),
            (dict, ct, rho, Chi)
        );

    // Constructors

        //- Construct from components
        flameletSootModel
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const volScalarField& rho,
            const volScalarField& Chi
        );

    // Selector

        static autoPtr<flameletSootModel> New
        (
            const psiReactionThermo& ct,
            const volScalarField& rho,
            const volScalarField& Chi
        );

    // Destructor

        virtual ~flameletSootModel();

    // Member Functions

        //- calculate the soot
        virtual void calculateFlamelet() = 0;
	
	    inline const volScalarField& nsoot()
        {
            return nsoot_;
        }

        inline const volScalarField& fv()
        {
            return fv_;
        }
        
        inline const volScalarField& soot()
        {
            return soot_;
        }        
        
        virtual inline const volScalarField& flameletSootRR() const;                       
        virtual inline const volScalarField& flameletRhosFvRR() const;        
        virtual inline const volScalarField& flameletCNpRR() const;        
        
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "flameletSootModelI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


#endif

// ************************************************************************* //

