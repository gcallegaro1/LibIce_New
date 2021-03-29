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


Description




Description


SourceFiles
    getVirtualSpeciesComposition.C

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "interpolation.H"
#include "psiReactionThermo.H"
#include "thermoPhysicsTypes.H"
//#include "basicMultiComponentMixture.H"

namespace Foam
{

    const label nVirtualSpecies = 7;
    const label nVirtualSpeciesDualFuel = 8;

    class virtualIndexing
    {
        public:
            enum virtualIndexes {fuel, CO2, H2O, O2, N2, CO, H2, premixedFuel};
    };

    class PSRtableTimeOrder
    {
        public:
            enum timeIndexes {time, T, p, Z, c, cDot, /*cMax,*/ fuel, CO2, H2O, O2, N2, CO, H2, END_};
    };

    class NOxOrder
    {
        public:
            enum NOxIndexes {noxTime, maxNOx, pvNOx, wNOx, END_};
    };

    scalarField getVirtualSpeciesComposition
    (
        scalar cFuel,
        scalar hFuel,
        scalar stoichiometricMixtureFraction,
        scalar Z,
        scalar T,
        scalar p,
        const scalarField& Yi,
        const PtrList<scalarField>& specieInfo,
        const PtrList<gasHThermoPhysics>& gasProperties,
        const labelList& virtualFuelIndexes
    );

    scalarField getVirtualSpeciesComposition5Sp
    (
        scalar cFuel,
        scalar hFuel,
        scalar stoichiometricMixtureFraction,
        scalar Z,
        scalar T,
        scalar p,
        const scalarField& Yi,
        const PtrList<scalarField>& specieInfo,
        const PtrList<gasHThermoPhysics>& gasProperties,
        const labelList& virtualFuelIndexes
    );

    scalarField getVirtualSpeciesCompositionMultiFuel
    (
        scalar cFuel,
        scalar hFuel,
        scalar stoichiometricMixtureFraction,
        scalar Z,
        scalar T,
        scalar p,
        const scalarField& Yi,
        const PtrList<scalarField>& specieInfo,
        const PtrList<gasHThermoPhysics>& gasProperties,
        const labelList& virtualFuelIndexes,
        const gasHThermoPhysics& singleFuelSpecie
    );

    scalarField getVirtualSpeciesCompositionDualFuel
    (
        scalar cFuel,
        scalar hFuel,
        scalar cFuelInAir,
        scalar hFuelInAir,
        scalar stoichiometricMixtureFraction,
        scalar Z,
        scalar T,
        scalar p,
        const scalarField& Y,
        const PtrList<scalarField>& specieInfo,
        const PtrList<gasHThermoPhysics>& gasProperties,
        const labelList& virtualFuelIndexes,
        const gasHThermoPhysics& premixedFuel,
        const gasHThermoPhysics& diffusiveFuel
    );

}
