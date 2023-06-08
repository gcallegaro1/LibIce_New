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

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<typename LFSmodel>
flameFrontInstabilityCorrection<LFSmodel>::flameFrontInstabilityCorrection
(
    const dictionary& dict,
    const volScalarField& Tu,
    const volScalarField& p,
    const volScalarField& Z 
)
:
LFSmodel(dict, Tu, p, Z),
alphaFFIC_(-1.62),
betaFFIC_(-2.56),
gammaFFIC_(0.40),
ScSlRefFFIC_(dimensionedScalar("ScSlRef", dimless, 2.6955)),
phiRefFFIC_(dimensionedScalar("phiRef", dimless, 0.5)),
pRefFFIC_(dimensionedScalar("pRef", dimPressure, 100000)),
TuRefFFIC_(dimensionedScalar("TuRef", dimTemperature, 298))
{
    if (dict.found("flameFrontInstabilityCorrectionCoeffs"))
    {
        const dictionary& FFICdict = dict.subDict("flameFrontInstabilityCorrectionCoeffs").subDict(LFSmodel::fuel_);
        
        alphaFFIC_ = FFICdict.lookupOrDefault<scalar>("alpha", alphaFFIC_);  
        betaFFIC_  = FFICdict.lookupOrDefault<scalar>("beta" , betaFFIC_ );
        gammaFFIC_ = FFICdict.lookupOrDefault<scalar>("gamma"   , gammaFFIC_);
        
        ScSlRefFFIC_ = FFICdict.lookupOrDefault<dimensionedScalar>("ScSlRef", ScSlRefFFIC_);  
        phiRefFFIC_  = FFICdict.lookupOrDefault<dimensionedScalar>("phiRef" , phiRefFFIC_ );
        pRefFFIC_    = FFICdict.lookupOrDefault<dimensionedScalar>("pRef"   , pRefFFIC_   );
        TuRefFFIC_   = FFICdict.lookupOrDefault<dimensionedScalar>("TuRef"  , TuRefFFIC_  );
    }
    
    Info << "Applying correction on laminar flame speed to account on thermo-diffusive instabilities." << endl;
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<typename LFSmodel>
flameFrontInstabilityCorrection<LFSmodel>::~flameFrontInstabilityCorrection()
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

template<typename LFSmodel>
tmp<volScalarField> flameFrontInstabilityCorrection<LFSmodel>::operator()() const
{
    //- The laminar flame speed is calculated only using the actual equivalence ratio (Eqvr),
    //  because if we have EGR with O2 the Phi (equivalence ratio user-specified) changes.
    
    const volScalarField& p = const_cast<volScalarField&>(LFSmodel::p_);
    
    const volScalarField& phi =
        const_cast<volScalarField&>(p.mesh().lookupObject<volScalarField>("Eqvr"));

    {
        tmp<volScalarField> Su0 = LFSmodel::operator()();
        
        correct
        (
            Su0,
            LFSmodel::p_,
            LFSmodel::Tu(),
            phi
        );
        
        return Su0;
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


} // End namespace Foam

// ************************************************************************* //
