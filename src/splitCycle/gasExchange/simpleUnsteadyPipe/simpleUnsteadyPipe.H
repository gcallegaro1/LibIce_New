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

Class
    Foam::simpleUnsteadyPipe

Description

SourceFiles
    simpleUnsteadyPipeI.H
    simpleUnsteadyPipe.C
    simpleUnsteadyPipeIO.C

\*---------------------------------------------------------------------------*/

#ifndef simpleUnsteadyPipe_H
#define simpleUnsteadyPipe_H

#include "fvMesh.H"
#include "unsteadyPipeInflowOutflow.H"
#include "engineValve0D.H"
#include "psiReactionThermo.H"
#include "mathematicalConstants.H"
#include "thermoPhysicsTypes.H"
#include "gasExchangeSystem.H"
#include "OFstream.H"
#include "fileName.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class simpleUnsteadyPipe Declaration
\*---------------------------------------------------------------------------*/

class simpleUnsteadyPipe
{
    // Private data

        //- reference to engine time
        const engineTime& engineTime_;

        //- reference to mesh
        const fvMesh& mesh_;

        //- name of the piple
        word name_;

        //-
        fileName pathFileName_;

        //-
        OFstream pipeSummary_;

        //- pipe length
        scalar L_;

        //- inlet/outlet
        unsteadyPipeInflowOutflow inletOutlet_;

        //- pipe diameter
        scalar d_;

        //- pipe volume
        scalar pipeVolume_;

        //- connection with cylinder
        engineValve0D cylFlow_;

        //- reference to thermo object
        const psiReactionThermo& thermo_;

        //- enthalpy
        scalar h_;

        //- enthalpy at pipe section
        scalar h0_;

        //- pressure
        scalar p_;

        //- temperature
        scalar T_;

        //- composition
        scalarField Y_;

        //- composition at pipe section
        scalarField Y0_;

        //- tracers composition
        scalarField Yt_;

        //- tracers composition at pipe section
        scalarField Yt0_;

        //PtrList<volScalarField> Ytracers_;        
        
        //- mass
        scalar mass_;

        //- inert chemical specie
        word inertSpecies_;

        //- thermodynamic properties of the species
        PtrList<gasHThermoPhysics> gasProperties_;

        //- reference to the cellZone the pipe is coupled with
        word cellZoneName_;

        //- nSectors
        scalar nSectors_;

        //- number of subcycles for integration
        label nSubCycles_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        simpleUnsteadyPipe(const simpleUnsteadyPipe&);

        //- Disallow default bitwise assignment
        void operator=(const simpleUnsteadyPipe&);


public:


    // Constructors

        //- Construct from components
        simpleUnsteadyPipe(const engineTime& engineTime, const fvMesh& mesh, const dictionary& dict, const psiReactionThermo& thermo);


        //- Destructor
        ~simpleUnsteadyPipe();


    // Member Functions

        // Access
        //- pipe length
        inline const scalar& L() const
        {
            return L_;
        }

        //- inlet/outlet
        inline const unsteadyPipeInflowOutflow& inletOutlet() const
        {
            return inletOutlet_;
        }

        //- pipe diameter
        inline const scalar& d() const
        {
            return d_;
        }

        //- connection with cylinder
        inline const engineValve0D& cylFlow() const
        {
            return cylFlow_;
        }

        //- reference to thermo object
        inline const psiReactionThermo& thermo() const
        {
            return thermo_;
        }

        //- enthalpy
        inline const scalar& h() const
        {
            return h_;
        }

        //- enthalpy
        inline scalar& h()
        {
            return h_;
        }

        //- pressure
        inline const scalar& p() const
        {
            return p_;
        }

        //- pressure
        inline scalar& p()
        {
            return p_;
        }

        //- temperature
        inline const scalar& T() const
        {
            return T_;
        }

        //- temperature
        inline scalar& T()
        {
            return T_;
        }

        //- composition
        inline const scalarField& Y() const
        {
            return Y_;
        }

        //- composition
        inline scalarField& Y()
        {
            return Y_;
        }

        //- mass
        inline const scalar& mass() const
        {
            return mass_;
        }

        //- mass
        inline scalar& mass()
        {
            return mass_;
        }


        inline const word& cellZoneName() const
        {
            return cellZoneName_;
        }


        // update thermodynamic properties of the pipe
        void update(gasExchangeSystem& gExh);

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
