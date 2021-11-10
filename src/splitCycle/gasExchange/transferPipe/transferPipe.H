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
    Foam::transferPipe

Description

SourceFiles
    transferPipeI.H
    transferPipe.C
    transferPipeIO.C

\*---------------------------------------------------------------------------*/

#ifndef transferPipe_H
#define transferPipe_H

#include "fvMesh.H"
#include "pipeInflowOutflow.H"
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
                         Class transferPipe Declaration
\*---------------------------------------------------------------------------*/

class transferPipe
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

        //- pipe diameter
        scalar d_;

        //- pipe volume
        scalar pipeVolume_;

        //- connection with cylinder
        engineValve0D cylFlowC_;

        //- connection with cylinder
        engineValve0D cylFlowE_;

        //- reference to thermo object
        const psiReactionThermo& thermo_;

        //- enthalpy
        scalar h_;

        //- pressure
        scalar p_;

        //- temperature
        scalar T_;

        //- composition
        scalarField Y_;

        //- mass
        scalar mass_;

        //- inert chemical specie
        word inertSpecies_;

        //- thermodynamic properties of the species
        PtrList<gasHThermoPhysics> gasProperties_;

        //- reference to the cellZone the pipe is coupled with
        word cellZoneNameC_;

        //- reference to the cellZone the pipe is coupled with
        word cellZoneNameE_;

        //- nSectors
        scalar nSectors_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        transferPipe(const transferPipe&);

        //- Disallow default bitwise assignment
        void operator=(const transferPipe&);


public:


    // Constructors

        //- Construct from components
        transferPipe(const engineTime& engineTime, const fvMesh& mesh, const dictionary& dict, const psiReactionThermo& thermo);


        //- Destructor
        ~transferPipe();


    // Member Functions

        // Access
        //- pipe length
        inline const scalar& L() const
        {
            return L_;
        }

        //- pipe diameter
        inline const scalar& d() const
        {
            return d_;
        }

        //- connection with cylinder
        inline const engineValve0D& cylFlowC() const
        {
            return cylFlowC_;
        }

        //- connection with cylinder
        inline const engineValve0D& cylFlowE() const
        {
            return cylFlowE_;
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

        inline const word& cellZoneNameC() const
        {
            return cellZoneNameC_;
        }

        inline const word& cellZoneNameE() const
        {
            return cellZoneNameE_;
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
