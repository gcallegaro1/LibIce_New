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
    Foam::scalarDissipationRate

Description
    Namespace for scalar dissipation rate models


Class
    Foam::computeChiStMean

Description

SourceFiles
    computeChiStMean.C

\*---------------------------------------------------------------------------*/

#ifndef computeChiStMean_H
#define computeChiStMean_H

#include "fvCFD.H"

namespace Foam
{

    void updateAlphaAndBeta
    (
        volScalarField& alpha,
        volScalarField& beta,
        const volScalarField& Z,
        const volScalarField& Z2
    );

}

#endif
