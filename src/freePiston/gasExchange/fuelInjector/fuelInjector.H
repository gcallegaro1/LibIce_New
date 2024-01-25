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
    Foam::fuelInjector

Description

SourceFiles
    fuelInjectorI.H
    fuelInjector.C
    fuelInjectorIO.C

\*---------------------------------------------------------------------------*/

#ifndef fuelInjector_H
#define fuelInjector_H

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
                         Class fuelInjector Declaration
\*---------------------------------------------------------------------------*/

class fuelInjector
{
    // Private data

        //- reference to engine time
        const engineTime& engineTime_;

        //- reference to mesh
        const fvMesh& mesh_;

        //- name of the injector
        word name_;

        //-
        fileName pathFileName_;

        //-
        OFstream injectorSummary_;

        scalar mass_;
        scalar HSOIStart_;
        scalar tStart_;
        scalar timeDuration_;
        bool injectionSet_;
        word fuelName_;
        scalar fuelTemperature_;
        label fuelIndex_;
        scalar hFuel_;
        scalar mfr_;
        Switch imposeAFRatio_;
        scalar targetAF_;



        //- reference to thermo object
        const psiReactionThermo& thermo_;

        //- thermodynamic properties of the species
        PtrList<gasHThermoPhysics> gasProperties_;

        //- reference to the cellZone the pipe is coupled with
        word cellZoneName_;

        //- nSectors
        scalar nSectors_;

        //- number of subcycles for integration
        label nSubCycles_;

        scalarField mfrTime_;
        scalarField mfrVal_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        fuelInjector(const fuelInjector&);

        //- Disallow default bitwise assignment
        void operator=(const fuelInjector&);


public:


    // Constructors

        //- Construct from components
        fuelInjector(const engineTime& engineTime, const fvMesh& mesh, const dictionary& dict, const psiReactionThermo& thermo);


        //- Destructor
        ~fuelInjector();


    // Member Functions

        // Access

        //- reference to thermo object
        inline const psiReactionThermo& thermo() const
        {
            return thermo_;
        }


        inline const word& cellZoneName() const
        {
            return cellZoneName_;
        }

        // update thermodynamic properties of the pipe
        void update(gasExchangeSystem& gExh);
        
        inline const scalar HSOIStart() const
        {
            return HSOIStart_;
        }

        inline bool& injectionSet() 
        {
            return injectionSet_;
        }
        
        void setInjection(scalar tStart);

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
