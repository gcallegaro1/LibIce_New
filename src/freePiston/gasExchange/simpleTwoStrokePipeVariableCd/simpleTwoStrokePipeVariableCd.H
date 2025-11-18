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
    Foam::simpleTwoStrokePipeVariableCd

Description

SourceFiles
    simpleTwoStrokePipeI.H
    simpleTwoStrokePipeVariableCd.C
    simpleTwoStrokePipeIO.C

\*---------------------------------------------------------------------------*/

#ifndef simpleTwoStrokePipeVariableCd_H
#define simpleTwoStrokePipeVariableCd_H

#include "fvMesh.H"
#include "pipeInflowOutflow.H"
#include "engineTwoStrokePort0DVariableCd.H"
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
                         Class simpleTwoStrokePipeVariableCd Declaration
\*---------------------------------------------------------------------------*/

class simpleTwoStrokePipeVariableCd
{
    // Private data

        //- reference to engine time
        const freePistonLinearGenerator& engineTime_;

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
        pipeInflowOutflow inletOutlet_;

        //- pipe diameter
        scalar d_;

        //- pipe volume
        scalar pipeVolume_;

        //- connection with cylinder
        engineTwoStrokePort0DVariableCd cylFlow_;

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

    // Private Member Functions

        //- Disallow default bitwise copy construct
        simpleTwoStrokePipeVariableCd(const simpleTwoStrokePipeVariableCd&);

        //- Disallow default bitwise assignment
        void operator=(const simpleTwoStrokePipeVariableCd&);


public:


    // Constructors

        //- Construct from components
        simpleTwoStrokePipeVariableCd(const freePistonLinearGenerator& engineTime, const fvMesh& mesh, const dictionary& dict, const psiReactionThermo& thermo);


        //- Destructor
        ~simpleTwoStrokePipeVariableCd();


    // Member Functions

        // Access
        //- pipe length
        inline const scalar& L() const
        {
            return L_;
        }

        //- inlet/outlet
        inline const pipeInflowOutflow& inletOutlet() const
        {
            return inletOutlet_;
        }

        //- pipe diameter
        inline const scalar& d() const
        {
            return d_;
        }

        //- connection with cylinder
        inline const engineTwoStrokePort0DVariableCd& cylFlow() const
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
        
        scalar pOverT() const
        {
            return p_/T_;
        }

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
