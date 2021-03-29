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

#ifndef pdfFunctions_H
#define pdfFunctions_H
#include "fvCFD.H"
#include "interpolation.H"
#include "pdfFunctionsI.H"

namespace Foam
{

    const scalar minZ_ = 1e-3;
    const scalar maxGa_ = 50.0;


    static scalar cof_[6]=
    {
        76.18009172947146,
        -86.50532032941677,
        24.01409824083091,
        -1.231739572450155,
        0.1208650973866179e-2,
        -0.5395239384953e-5
    };

    // compute gamma function for pdf
    scalar gammaFunction(const scalar a);

    //Returns the value ln[G(xx)] for xx > 0.
    scalar gammln(scalar xx);

    //Returns the value of the beta function B(z;w).
    scalar Beta(scalar z, scalar w);

    // inverse error function
    scalar erfinv(const scalar a);

    // inverse complementary error function
    scalar erfcinv(const scalar a);

    scalar pdf
    (
        scalar gammaNum,
        scalar gammaDen,
        scalar alpha,
        scalar beta,
        scalar z
    );

    scalar pdf
    (
        scalar alpha,
        scalar beta,
        scalar z
    );

    scalar Beta1
    (
        scalar Z,
        scalar Z2
    );

    scalar Beta2
    (
        scalar Z,
        scalar Z2
    );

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
        scalarField& avgY,
        const dictionary& interpolationSchemes
    );

/*
    inline double fastPow(double a, double b);
    
    inline scalar fastPdf
    (
        scalar alpha,
        scalar beta,
        scalar z
    );
*/

}

#endif
