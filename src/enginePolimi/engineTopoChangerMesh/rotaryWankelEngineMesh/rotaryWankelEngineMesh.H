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
    Foam::rotaryWankelEngineMesh

Description
    Foam::rotaryWankelEngineMesh

SourceFiles
    rotaryWankelEngineMesh.C

\*---------------------------------------------------------------------------*/

#ifndef rotaryWankelEngineMesh_H
#define rotaryWankelEngineMesh_H

#include "engineTopoChangerMesh.H"
#include "dimensionedScalar.H"
#include "wankelRotor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class rotaryWankelEngineMesh Declaration
\*---------------------------------------------------------------------------*/

class rotaryWankelEngineMesh
:
    public engineTopoChangerMesh
{
    // Private data

        wankelRotor rotor_;
        label statorIndex_;
        label rotorIndex_;
        
        pointField p0_;
        scalarField gamma0_;
        
        const rotaryWankel& wankelTime_;
        
        label geometryResolution_;
        
        scalarField gammaRotor_;
        scalarField thetaRotor_;
        
        scalarField gammaStator_;
        scalarField thetaStator_;        

    // Private Member Functions

        //- Disallow default bitwise copy construct
        rotaryWankelEngineMesh(const rotaryWankelEngineMesh&);

        //- Disallow default bitwise assignment
        void operator=(const rotaryWankelEngineMesh&);

        //- add point zones
        void addZones();
        
        //- initialize initial points and angles
        void initp0gamma0();
        
        scalarField computeGamma();
        
        vector rotorPoint(const vector& innerPoint, scalar thetaOrg, scalar thetaCurr);
        vector statorPoint(const vector& innerPoint, scalar theta);
        
        
public:

    //- Runtime type information
    TypeName("Wankel");


    // Constructors

        //- Construct from IOobject

        explicit rotaryWankelEngineMesh(const IOobject& io, bool addZonesAndModifiers);

    // Destructor

        ~rotaryWankelEngineMesh();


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
