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
    Foam::scalarDissipationRate

Description
    Abstract class for computation of scalar dissipation rate for the RIF combustion model

SourceFiles
    scalarDissipationRate.C
    scalarDissipationRateNew.C

\*---------------------------------------------------------------------------*/

#include "pdfFunctions.H"
#include "DynamicList.H"

namespace Foam
{

void integratePDF
(
    const scalar& Z,
    const scalar& Z2,
    const PtrList<volScalarField>& Y,
    const fvMesh& mesh,
    autoPtr<interpolation<scalar> >& YInterpolator,
    const scalarField& fi,
    const label& N,
    const label& M,
    const scalar& epsilon,
    scalarField& avgY,
    const dictionary& interpolationSchemes
)
{
    scalar alpha = Beta1(Z, Z2);
    scalar beta = Beta2(Z, Z2);

    DynamicList<scalar> zPoints;
    label nZPoints = 1;
    scalar curZ = epsilon;
    zPoints.append(curZ);

    forAll(fi, kk)
    {
        label pointsInInterval = N;

        if(fi[kk] >= 0.1 && fi[kk] <= 0.9)
        {
            pointsInInterval = M;
        }

        scalar delta = 0;

        if(kk == 0)
        {
            delta = fi[0] - epsilon;
        }
        else
        {
            delta = fi[kk] - fi[kk];
        }

        delta /= scalar(pointsInInterval);       
        
        for(label ni = 0; ni < pointsInInterval; ni++)
        {
            curZ += delta;
            zPoints.append(curZ);
            nZPoints++;                        
        }    
        
    }

    zPoints.shrink();

    PtrList<scalarField> interpolatedY(Y.size());
    forAll(interpolatedY, i)
    {
        interpolatedY.set
        (
            i,
            new scalarField(nZPoints, 0.0)
        );
    }

    scalar minX = min(mesh.points()).x();
    scalar maxX = max(mesh.points()).x();

    scalar minY = min(mesh.points()).y();
    scalar maxY = max(mesh.points()).y();

    scalar minZ = min(mesh.points()).z();
    scalar maxZ = max(mesh.points()).z();
    
    scalar avgy = 0.5 * (minY + maxY);
    scalar avgz = 0.5 * (minZ + maxZ);

    forAll(interpolatedY, ns)
    {
        
        YInterpolator = interpolation<scalar>::New(interpolationSchemes, Y[ns]);

        for(label jj = 0; jj < nZPoints; jj++)
        {
            point p(zPoints[jj], avgy, avgz);
            label celli = mesh.findCell(p);
            interpolatedY[ns][jj] = YInterpolator->interpolate(p, celli );
        }

        YInterpolator.clear();

    }



}




}
