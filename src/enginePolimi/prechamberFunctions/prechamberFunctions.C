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
    Namespace for scalar dissipation rate models


Class

Description

SourceFiles

\*---------------------------------------------------------------------------*/

#include "prechamberFunctions.H"

namespace Foam
{

    scalar jetPenetration
    (
        const volScalarField& Z,
        const vector position,
        const vector direction,
        const scalar prc
    )
    {

      scalar jetPen = 0.0;


      //vector posInjector = refInjector.position(0);
      //vector dirInjection = refInjector.direction(0, 0.0);

      scalar maxJetPen = -GREAT;

      forAll(Z, celli)
      {
           vector posCells = (Z.mesh().cellCentres()[celli] - position);

           if(mag(posCells/mag(posCells) & direction/mag(direction)) > 0.98)
           {
               if((mag(posCells) > maxJetPen) && (Z[celli] > prc))
               {
                    maxJetPen = mag((posCells));
               }
           }
      }

      reduce(maxJetPen, maxOp<scalar>());

      return max(maxJetPen, 0);

    }


    scalar chamberVolumeAverage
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

    scalar chamberVolumeAverage
    (
        const volScalarField& f,
        const fvMesh& mesh,
        const labelList& chamberCells
    )
    {

        scalar sumField = 0;
        scalar sumVolume = 0;

        forAll(chamberCells, celli)
        {
            label curCell = chamberCells[celli];
            sumField += mesh.V()[curCell]*f[curCell];
            sumVolume += mesh.V()[curCell];
        }

        reduce(sumField, sumOp<scalar>());
        reduce(sumVolume, sumOp<scalar>());

        return sumField/sumVolume;
    }

    scalar chamberMassAverage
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


    scalar chamberMassAverage
    (
        const volScalarField& rho,
        const volScalarField& f,
        const fvMesh& mesh,
        const labelList& chamberCells
    )
    {

        scalar sumField = 0;
        scalar sumMass = 0;

        forAll(chamberCells, celli)
        {
            label curCell = chamberCells[celli];
            sumField += rho[curCell]*mesh.V()[curCell]*f[curCell];
            sumMass += rho[curCell]*mesh.V()[curCell];
        }

        reduce(sumField, sumOp<scalar>());
        reduce(sumMass, sumOp<scalar>());

        return sumField/sumMass;
    }

    scalar chamberMassIntegral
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

    scalar chamberMassIntegral
    (
        const volScalarField& rho,
        const volScalarField& f,
        const fvMesh& mesh,
        const labelList& chamberCells
    )
    {

        scalar sumField = 0;

        forAll(chamberCells, celli)
        {
            label curCell = chamberCells[celli];
            sumField += rho[curCell]*mesh.V()[curCell]*f[curCell];
        }
        
        reduce(sumField, sumOp<scalar>());

        return sumField;
    }
    
    scalar chamberMassIntegralV0
    (
        const volScalarField& rho,
        const volScalarField& f,
        const fvMesh& mesh,
        const labelList& chamberCells
    )
    {

        scalar sumField = 0;

        forAll(chamberCells, celli)
        {
            label curCell = chamberCells[celli];
            sumField += rho[curCell]*mesh.V0()[curCell]*f[curCell];
        }
        
        reduce(sumField, sumOp<scalar>());

        return sumField;
    }

    scalar chamberMax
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

    scalar chamberMax
    (
        const volScalarField& f,
        const fvMesh& mesh,
        const labelList& chamberCells
    )
    {

        scalar maxField = -GREAT;

        forAll(chamberCells, celli)
        {
            label curCell = chamberCells[celli];
            if(f[curCell] > maxField)
            {
                maxField = f[curCell];
            }
        }

        reduce(maxField, maxOp<scalar>());

        return maxField;
    }

    scalar chamberMin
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


    scalar chamberMin
    (
        const volScalarField& f,
        const fvMesh& mesh,
        const labelList& chamberCells
    )
    {

        scalar minField = GREAT;

        forAll(chamberCells, celli)
        {
            label curCell = chamberCells[celli];
            if(f[curCell] < minField)
            {
                minField = f[curCell];
            }
        }

        reduce(minField, maxOp<scalar>());

        return minField;

    }

}
