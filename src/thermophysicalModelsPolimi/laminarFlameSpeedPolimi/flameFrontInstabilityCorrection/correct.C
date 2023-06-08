/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM; if not, write to the Free Software Foundation,
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

\*---------------------------------------------------------------------------*/

#include "flameFrontInstabilityCorrection.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //
    
template<class LFSmodel>
void flameFrontInstabilityCorrection<LFSmodel>::correct
(
    tmp<volScalarField> tSu0,
    const volScalarField& p,
    const volScalarField& Tu,
    const volScalarField& phi
) const
{
//     dimensionedScalar ScSlRef("ScSlRef", dimless, 2.6955);
//     dimensionedScalar phiRef("phiRef", dimless, 0.5);
//     scalar a1 = -1.62;
//     scalar a2 = -2.56;
//     scalar a3 = 0.40;
//     dimensionedScalar TuRef("TuRef", dimTemperature, 298);
//     dimensionedScalar pRef("pRef", dimPressure, 100000);
    
    volScalarField phiRatio
    (
        IOobject
        (
            "phiRatio",
            p.time().timeName(),
            p.db(),
            IOobject::NO_READ,
         IOobject::NO_WRITE,
         false
        ),
        p.mesh(),
        dimensionedScalar("one", dimless, 1.0)
    );
    
    volScalarField TuRatio
    (
        IOobject
        (
            "TuRatio",
            p.time().timeName(),
            p.db(),
            IOobject::NO_READ,
         IOobject::NO_WRITE,
         false
        ),
        p.mesh(),
        dimensionedScalar("one", dimless, 1.0)
    );
    
    volScalarField pressureRatio
    (
        IOobject
        (
            "pressureRatio",
            p.time().timeName(),
            p.db(),
            IOobject::NO_READ,
         IOobject::NO_WRITE,
         false
        ),
        p.mesh(),
        dimensionedScalar("one", dimless, 1.0)
    );
    
    volScalarField corrRatio
    (
        IOobject
        (
            "corrRatio",
            p.time().timeName(),
            p.db(),
            IOobject::NO_READ,
         IOobject::NO_WRITE,
         false
        ),
        p.mesh(),
        dimensionedScalar("one", dimless, 1.0)
    );
    
    phiRatio = phi/phiRefFFIC_;
    TuRatio = Tu/TuRefFFIC_;
    pressureRatio = p/pRefFFIC_;
    
    corrRatio = dimensionedScalar(1.0) + (ScSlRefFFIC_ - dimensionedScalar(1.0)) * pow(phiRatio,alphaFFIC_) * pow(TuRatio,betaFFIC_) * pow(pressureRatio,gammaFFIC_);
    
    volScalarField& Su0 = tSu0.ref();
    
    forAll(Su0, celli)
    {
        Su0[celli] *= corrRatio[celli];
        
    }
    
    volScalarField::Boundary& bSu0 =  Su0.boundaryFieldRef();
    
    forAll(Su0.boundaryField(), patchi)
    {
        forAll(Su0.boundaryField()[patchi], facei)
        {
            bSu0[patchi][facei] *= corrRatio.boundaryField()[patchi][facei];
        }
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
