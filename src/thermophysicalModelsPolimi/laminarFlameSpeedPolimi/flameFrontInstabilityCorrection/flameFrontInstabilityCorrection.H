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

Class
    flameFrontInstabilityCorrection

Description

SourceFiles
    flameFrontInstabilityCorrection.C

\*---------------------------------------------------------------------------*/

#ifndef flameFrontInstabilityCorrection_H
#define flameFrontInstabilityCorrection_H

#include "laminarFlameSpeed.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class tabulatedLFS Declaration
\*---------------------------------------------------------------------------*/

template<class LFSmodel>
class flameFrontInstabilityCorrection
:
    public LFSmodel
{
    // Private data
    scalar alphaFFIC_;
    scalar betaFFIC_;
    scalar gammaFFIC_;
    dimensionedScalar ScSlRefFFIC_;
    dimensionedScalar phiRefFFIC_;
    dimensionedScalar pRefFFIC_;
    dimensionedScalar TuRefFFIC_;
    
    // Private Member Functions
        void correct
        (
            tmp<volScalarField> tSu0,
            const volScalarField& p,
            const volScalarField& Tu,
            const volScalarField& phi
        ) const;

        //- Construct as copy (not implemented)
        flameFrontInstabilityCorrection(const flameFrontInstabilityCorrection&);

        void operator=(const flameFrontInstabilityCorrection&);

public:

    //- Runtime type information
    TypeName((LFSmodel::typeName + word("WithFlameFrontInstabilityCorrection")).c_str());

    // Constructors

    flameFrontInstabilityCorrection
    (
        const dictionary&,
        const volScalarField&,
        const volScalarField&,
        const volScalarField&
    );

    // Destructor
    
    ~flameFrontInstabilityCorrection();


    // Member functions

        //- Return the laminar flame speed [m/s]
        tmp<volScalarField> operator()() const; //Overloading

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif


// ************************************************************************* //
