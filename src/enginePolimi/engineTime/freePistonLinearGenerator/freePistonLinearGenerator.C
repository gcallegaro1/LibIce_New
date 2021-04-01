/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2017-2018 OpenFOAM Foundation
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

\*---------------------------------------------------------------------------*/

#include "freePistonLinearGenerator.H"
#include "addToRunTimeSelectionTable.H"
#include "fvCFD.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(freePistonLinearGenerator, 0);
    addToRunTimeSelectionTable(engineTime, freePistonLinearGenerator, dictionary);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::freePistonLinearGenerator::freePistonLinearGenerator
(
    const word& name,
    const fileName& rootPath,
    const fileName& caseName,
    const fileName& systemName,
    const fileName& constantName,
    const fileName& dictName
)
:
    engineTime
    (
        name,
        rootPath,
        caseName,
        systemName,
        constantName
    ),
    
    pistonPositionTime_
    (
        Function1<scalar>::New("pistonPositionTime", dict_)
    ),
    
    cGasSpring_(readScalar(dict_.lookup("cGasSpring"))),
    pistonMass_(readScalar(dict_.lookup("pistonMass"))),
    p0Gas_(readScalar(dict_.lookup("p0Gas"))),
    kGasSpring_(readScalar(dict_.lookup("kGasSpring"))),
    VGasSpring_(readScalar(dict_.lookup("VGasSpring"))),
    pistonVel_(0.0),    
    actualPistonPosition_(0.0),    
    oldPistonPosition_(actualPistonPosition_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::freePistonLinearGenerator::theta() const
{
    return value();
}


Foam::word Foam::freePistonLinearGenerator::unit() const
{
    return " s";
}


Foam::scalar Foam::freePistonLinearGenerator::deltaTheta() const
{
    return deltaTValue();
}


Foam::scalar Foam::freePistonLinearGenerator::pistonPosition(const scalar theta) const
{
    if(theta == this->value())
    {
        return oldPistonPosition_;
    }
    else
    {
    
        //if(this->foundObject<volScalarField>("p"))
        {
          
            const fvMesh& mesh = this->lookupObject<fvMesh>("region0");  
            
            Info << "FOUND P" << endl;
       
            const volScalarField& p =
            (mesh.lookupObject<volScalarField>("p"));
            
            scalar pistonArea = 0;
            scalar pistonForce = 0;
            
            label pistonPatchID = p.mesh().boundaryMesh().findPatchID("piston");
            
            const fvPatch& pistonPatch = p.mesh().boundary()[pistonPatchID];
            
            forAll(pistonPatch, facei)
            {
                pistonArea += pistonPatch.magSf()[facei];
                pistonForce +=  pistonPatch.magSf()[facei] * p.boundaryField()[pistonPatchID][facei];
            }

            Info << "Cylinder gas force = " << pistonForce << endl;
            
            scalar gasSpringArea = pistonArea * cGasSpring_;
            scalar deltaVGasSpring = gasSpringArea * (actualPistonPosition_);
            scalar curVGasSpring =  VGasSpring_ +  deltaVGasSpring;
            
            scalar pGasSpring = p0Gas_ * pow(VGasSpring_/curVGasSpring, kGasSpring_);              
            
            scalar gasSpringForce = pGasSpring * gasSpringArea;

            Info << "Gas Spring force = " << gasSpringForce << endl;
            
            scalar Ftot = gasSpringForce - pistonForce;

            Info << "Total force = " << Ftot << endl;
                    
            scalar deltaT = this->deltaTValue();
            
            scalar pistonVel0 = pistonVel_;
            
            pistonVel_ += Ftot/pistonMass()*deltaT;

            Info << "Actual piston velocity = " << pistonVel_ << endl;
            
            actualPistonPosition_ += pistonVel_*deltaT;

            Info << "Actual piston position = " << actualPistonPosition_ << endl;
                    
            oldPistonPosition_ = actualPistonPosition_;
            
            return actualPistonPosition_;        
        }    
    }                                                           

//    oldPistonPosition_ = actualPistonPosition_;            
    
//    return pistonPositionTime_->value(theta);
}


// ************************************************************************* //
