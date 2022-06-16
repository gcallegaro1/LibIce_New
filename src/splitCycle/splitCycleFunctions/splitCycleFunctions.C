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

Class

Description

SourceFiles

\*---------------------------------------------------------------------------*/

#include "splitCycleFunctions.H"

namespace Foam
{



    scalar adjustCrankAngle(const scalar& theta)
    {

        label curCycle = theta/360.0;

        if(theta < 0 && curCycle == 0)
        {
            curCycle = -1;
        }

        scalar curTheta = theta - curCycle * 360.0;

        return curTheta;

    }


    scalar chamberScVolumeAverage
    (
        const volScalarField& f,
        const fvMesh& mesh,
        const word& cellZoneName
    )
    {
        label cellZoneID = mesh.cellZones().findZoneID(cellZoneName);
        const cellZone& cz = mesh.cellZones()[cellZoneID];

        scalar sumField = 0;
        scalar sumVolume = 0;

        forAll(cz, celli)
        {
            label curCell = cz[celli];
            sumField += mesh.V()[curCell]*f[curCell];
            sumVolume += mesh.V()[curCell];
        }

        reduce(sumField, sumOp<scalar>());
        reduce(sumVolume, sumOp<scalar>());

        return sumField/sumVolume;
    }

    scalar chamberScMassAverage
    (
        const volScalarField& rho,
        const volScalarField& f,
        const fvMesh& mesh,
        const word& cellZoneName
    )
    {
        label cellZoneID = mesh.cellZones().findZoneID(cellZoneName);
        const cellZone& cz = mesh.cellZones()[cellZoneID];

        scalar sumField = 0;
        scalar sumMass = 0;

        forAll(cz, celli)
        {
            label curCell = cz[celli];
            sumField += rho[curCell]*mesh.V()[curCell]*f[curCell];
            sumMass += rho[curCell]*mesh.V()[curCell];
        }

        reduce(sumField, sumOp<scalar>());
        reduce(sumMass, sumOp<scalar>());

        return sumField/sumMass;
    }

    scalar chamberScMassIntegral
    (
        const volScalarField& rho,
        const volScalarField& f,
        const fvMesh& mesh,
        const word& cellZoneName
    )
    {

        label cellZoneID = mesh.cellZones().findZoneID(cellZoneName);
        const cellZone& cz = mesh.cellZones()[cellZoneID];

        scalar sumField = 0;

        forAll(cz, celli)
        {
            label curCell = cz[celli];
            sumField += rho[curCell]*mesh.V()[curCell]*f[curCell];
        }

        reduce(sumField, sumOp<scalar>());

        return sumField;
    }


    scalar chamberScMax
    (
        const volScalarField& f,
        const fvMesh& mesh,
        const word& cellZoneName
    )
    {

        label cellZoneID = mesh.cellZones().findZoneID(cellZoneName);
        const cellZone& cz = mesh.cellZones()[cellZoneID];

        scalar maxField = -GREAT;

        forAll(cz, celli)
        {
            label curCell = cz[celli];
            if(f[curCell] > maxField)
            {
                maxField = f[curCell];
            }
        }

        reduce(maxField, maxOp<scalar>());

        return maxField;
    }

    scalar chamberScMin
    (
        const volScalarField& f,
        const fvMesh& mesh,
        const word& cellZoneName
    )
    {

        label cellZoneID = mesh.cellZones().findZoneID(cellZoneName);
        const cellZone& cz = mesh.cellZones()[cellZoneID];

        scalar minField = GREAT;

        forAll(cz, celli)
        {
            label curCell = cz[celli];
            if(f[curCell] < minField)
            {
                minField = f[curCell];
            }
        }

        reduce(minField, maxOp<scalar>());

        return minField;
    }



}
