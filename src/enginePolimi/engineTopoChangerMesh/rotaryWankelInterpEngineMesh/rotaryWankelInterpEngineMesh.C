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

\*---------------------------------------------------------------------------*/

#include "rotaryWankelInterpEngineMesh.H"
#include "addToRunTimeSelectionTable.H"
#include "fvcMeshPhi.H"
#include "surfaceInterpolate.H"
#include "unitConversion.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(rotaryWankelInterpEngineMesh, 0);

addToRunTimeSelectionTable(engineTopoChangerMesh, rotaryWankelInterpEngineMesh, IOobject);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

rotaryWankelInterpEngineMesh::rotaryWankelInterpEngineMesh
(
    const IOobject& io,
    bool addZonesAndMods
)
:
    engineTopoChangerMesh(io),
    dynamicMeshCoeffs_(engTime().engineDict().optionalSubDict(typeName + "Coeffs")),
    pointInterpolator_(*this, dynamicMeshCoeffs_),
    displacement_(dynamicMeshCoeffs_.lookup("displacement")),
    points0_
    (
        displacement_
      ? new pointIOField(points0IO(*this))
      : nullptr
    ),
    velocityMotionCorrection_(*this, engTime().engineDict()),
    rotor_(*this, engTime().engineDict().subDict("wankelRotor")),
    wankelTime_(dynamic_cast<const rotaryWankel&>(engTime()))
    
{

    bool foundRotor = false;
    bool foundStator = false;

    forAll(boundary(), i)
    {
        if (boundary()[i].name() == rotor_.rotorPatchID().name())
        {
            rotorIndex_ = i;
            foundRotor = true;
        }
        else if (boundary()[i].name() == rotor_.statorPatchID().name())
        {
            statorIndex_ = i;
            foundStator = true;
        }
    }

    Info << "rotorIndex = " << rotorIndex_ << ", name = " << rotor_.rotorPatchID().name() << endl;    
    //Info << "statorIndex = " << statorIndex_ << ", name = " << rotor_.statorPatchID().name()<< endl;    

    reduce(foundRotor, orOp<bool>());
    //reduce(foundStator, orOp<bool>());

    if (!foundRotor)
    {
        FatalErrorIn("engineMesh::engineMesh(const IOobject& io)")
            << "cannot find rotor patch"
            << exit(FatalError);
    }
    
    /*
    if (!foundStator)
    {
        FatalErrorIn("engineMesh::engineMesh(const IOobject& io)")
            << "cannot find stator patch"
            << exit(FatalError);
    }
    */
    
    Info << "speed is " << wankelTime_.rpm() << endl;

}



// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

rotaryWankelInterpEngineMesh::~rotaryWankelInterpEngineMesh()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool rotaryWankelInterpEngineMesh::update()
{
    
/*    
    if (displacement_)
    {
        fvMesh::movePoints(points0_() + pointInterpolator_.curPointField()());
    }
    else
    {
        fvMesh::movePoints(pointInterpolator_.curPointField());
    }
*/

    if (displacement_)
    {
        pointField newPoints = points0_() + pointInterpolator_.curPointField()();

        if (engTime().foundObject<surfaceScalarField>("phi"))
        {
            surfaceScalarField& phi =
                engTime().lookupObjectRef<surfaceScalarField>("phi");

            const volScalarField& rho =
                engTime().lookupObject<volScalarField>("rho");

            const volVectorField& U =
                engTime().lookupObject<volVectorField>("U");

            bool absolutePhi = false;
            if (moving())
            {
                phi += fvc::interpolate(rho)*fvc::meshPhi(rho, U);
                absolutePhi = true;
            }

            movePoints(newPoints);

            if (absolutePhi)
            {
                phi -= fvc::interpolate(rho)*fvc::meshPhi(rho, U);
            }
        }
        else
        {
            movePoints(newPoints);
        }

        //fvMesh::movePoints(newPoints);
    }
    else
    {
        pointField newPoints = pointInterpolator_.curPointField();
        
        if (engTime().foundObject<surfaceScalarField>("phi"))
        {
            surfaceScalarField& phi =
                engTime().lookupObjectRef<surfaceScalarField>("phi");

            const volScalarField& rho =
                engTime().lookupObject<volScalarField>("rho");

            const volVectorField& U =
                engTime().lookupObject<volVectorField>("U");

            bool absolutePhi = false;
            if (moving())
            {
                phi += fvc::interpolate(rho)*fvc::meshPhi(rho, U);
                absolutePhi = true;
            }

            movePoints(newPoints);

            if (absolutePhi)
            {
                phi -= fvc::interpolate(rho)*fvc::meshPhi(rho, U);
            }
        }
        else
        {
            movePoints(newPoints);
        }


//        fvMesh::movePoints(newPoints);
    }


    velocityMotionCorrection_.update();

    return false;    
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
