/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 1991-2009 OpenCFD Ltd.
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
    Foam::rotaryWankelInterpEngineMesh

Description
    Foam::rotaryWankelInterpEngineMesh

SourceFiles
    rotaryWankelInterpEngineMesh.C

\*---------------------------------------------------------------------------*/

#ifndef rotaryWankelInterpEngineMesh_H
#define rotaryWankelInterpEngineMesh_H

#include "engineTopoChangerMesh.H"
#include "dimensionedScalar.H"
#include "wankelRotor.H"
#include "dynamicMeshPointInterpolator.H"
//#include "velocityMotionCorrector.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class rotaryWankelInterpEngineMesh Declaration
\*---------------------------------------------------------------------------*/

class rotaryWankelInterpEngineMesh
:
    public engineTopoChangerMesh
{

    // Private Data

        dictionary dynamicMeshCoeffs_;

        dynamicMeshPointInterpolator pointInterpolator_;

        const Switch displacement_;

        //- Starting points
        autoPtr<pointIOField> points0_;

        //- Optional list of vectorFields to update for mesh motion
        //  For modern solvers using Uf and correctPhi to update the flux
        //  after motion it is not necessary to specify a "velocityFields" list
        velocityMotionCorrection velocityMotionCorrection_;


    // Private data

        wankelRotor rotor_;
        label statorIndex_;
        label rotorIndex_;
               
        const rotaryWankel& wankelTime_;
        
    // Private Member Functions

        //- Disallow default bitwise copy construct
        rotaryWankelInterpEngineMesh(const rotaryWankelInterpEngineMesh&);

        //- Disallow default bitwise assignment
        void operator=(const rotaryWankelInterpEngineMesh&);
      
        
public:

    //- Runtime type information
    TypeName("WankelInterp");


    // Constructors

        //- Construct from IOobject

        explicit rotaryWankelInterpEngineMesh(const IOobject& io, bool addZonesAndModifiers);

    // Destructor

        ~rotaryWankelInterpEngineMesh();


    // Member Functions

        // Edit

            virtual bool update();
            void setBoundaryVelocity(volVectorField& U){};
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
