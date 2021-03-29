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

namespace Foam
{
    scalar cylinderWeightedAverage(const volScalarField& f, word cylinderOutputCellsName);
    scalar cylinderMassWeightedAverage(const volScalarField& f, const volScalarField& rho, word cylinderOutputCellsName);    
    scalar cylinderVolume(const fvMesh& mesh, word cylinderOutputCellsName);    
    scalar cylinderOldVolume(const fvMesh& mesh, word cylinderOutputCellsName);    
    scalar cylinderIntegrate(const volScalarField& f, word cylinderOutputCellsName);    

    scalar cylinderWeightedAverage(const volScalarField& f, const labelList& cylinderCells);
    scalar cylinderMassWeightedAverage(const volScalarField& f, const volScalarField& rho, const labelList& cylinderCells);
    scalar cylinderVolume(const fvMesh& mesh, const labelList& cylinderCells);
    scalar cylinderOldVolume(const fvMesh& mesh, const labelList& cylinderCells);
    scalar cylinderIntegrate(const volScalarField& f, const labelList& cylinderCells);  

}
