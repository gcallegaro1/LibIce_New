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
    sootModel

Description
    base class for phenomenological soot modelling 

\*---------------------------------------------------------------------------*/

#ifndef sootModel_H
#define sootModel_H

#include "autoPtr.H"
#include "runTimeSelectionTables.H"

#include "fluidThermoMomentumTransportModel.H"
#include "psiReactionThermophysicalTransportModel.H"

#include "psiReactionThermo.H"

#include "IOdictionary.H"
#include "primitiveFieldsFwd.H"
#include "volFieldsFwd.H"
#include "surfaceFieldsFwd.H"
#include "fvMatricesFwd.H"
#include "nearWallDist.H"
#include "geometricOneField.H"

#include "fvc.H"
#include "fvm.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                           Class sootModel Declaration
\*---------------------------------------------------------------------------*/

class sootModel
{

protected:

        const psiReactionThermo& psiReactionThermo_;
        const volScalarField& rho_;
        const volVectorField& U_;
        const surfaceScalarField& phi_;
        const compressible::momentumTransportModel& turbulence_;

        dimensionedScalar Sct_;
       
public:

    //- Runtime type information
        TypeName("sootModel");


        declareRunTimeSelectionTable
        (
            autoPtr,
            sootModel,
            dictionary,
            (
                const dictionary& dict,
                const psiReactionThermo& ct,
                const volScalarField& rho,
                const volVectorField& U,
                const surfaceScalarField& phi,    
                const compressible::momentumTransportModel& turbulence
            ),
            (dict, ct, rho, U, phi, turbulence)
        );
        
    // Constructors

        //- Construct from components
        sootModel
        (
            const dictionary& dict,
            const psiReactionThermo& ct,
            const volScalarField& rho,
            const volVectorField& U,
            const surfaceScalarField& phi,    
            const compressible::momentumTransportModel& turbulence
        );
    
    // Selector

        static autoPtr<sootModel> New
        (
            const psiReactionThermo&,
            const volScalarField& rho,
            const volVectorField& U,
            const surfaceScalarField& phi,  
            const compressible::momentumTransportModel& turbulence
        );

    // Destructor

        virtual ~sootModel();

    // Member Functions

        //- calculate the soot
        virtual void calculate() = 0;

        //- calculate the soot distribution
        virtual void calculateGDI(const volScalarField& Tb) = 0;

        //- calculate the soot
        virtual void calculateFlamelet
        (
            const volScalarField& Chi    
        ) = 0;


};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //

