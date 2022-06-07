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

#ifndef prechamberFunctions_H
#define prechamberFunctions_H
#include "fvCFD.H"
#include "interpolation.H"

namespace Foam
{



    scalar jetPenetration
    (
        const volScalarField& Z,
        const vector position,
        const vector direction,
        const scalar prc
    );


    scalar chamberVolumeAverage
    (
        const volScalarField& f,
        const fvMesh& mesh,
        const word& cellZoneName
    );


    scalar chamberVolumeAverage
    (
        const volScalarField& f,
        const fvMesh& mesh,
        const labelList& chamberCells
    );


    scalar chamberMassAverage
    (
        const volScalarField& rho,
        const volScalarField& f,
        const fvMesh& mesh,
        const word& cellZoneName
    );


    scalar chamberMassAverage
    (
        const volScalarField& rho,
        const volScalarField& f,
        const fvMesh& mesh,
        const labelList& chamberCells
    );

    scalar chamberMassIntegral
    (
        const volScalarField& rho,
        const volScalarField& f,
        const fvMesh& mesh,
        const word& cellZoneName
    );

    scalar chamberMassIntegral
    (
        const volScalarField& rho,
        const volScalarField& f,
        const fvMesh& mesh,
        const labelList& chamberCells
    );


    scalar chamberMax
    (
        const volScalarField& f,
        const fvMesh& mesh,
        const word& cellZoneName
    );


    scalar chamberMax
    (
        const volScalarField& f,
        const fvMesh& mesh,
        const labelList& chamberCells
    );


    scalar chamberMin
    (
        const volScalarField& f,
        const fvMesh& mesh,
        const word& cellZoneName
    );


    scalar chamberMin
    (
        const volScalarField& f,
        const fvMesh& mesh,
        const labelList& chamberCells
    );


}

#endif
