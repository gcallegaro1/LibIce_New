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
#include "wedgeFvPatch.H"
#include "cyclicFvPatch.H"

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
    
    bore_(dict_.lookup("bore")),
    
    pistonPositionTime_
    (
        Function1<scalar>::New("pistonPositionTime", dict_)
    ),
    
    cGasSpring_(readScalar(dict_.lookup("cGasSpring"))),
    cVolGasSpring_(readScalar(dict_.lookup("cVolGasSpring"))),
    pistonMass_(readScalar(dict_.lookup("pistonMass"))),
    p0Gas_(readScalar(dict_.lookup("p0Gas"))),
    kGasSpring_(readScalar(dict_.lookup("kGasSpring"))),
    V0GasSpring_(-1),
    VGasSpring_(V0GasSpring_),
    pistonVel_(0.0),    
    actualPistonPosition_(0.0),    
    oldPistonPosition_(actualPistonPosition_),
    Cf_(readScalar(dict_.lookup("Cf"))),
    Fel_(0.0),
    i_(0.0),
    e1_(0.0),
    e2_(0.0),
    e3_(0.0),
    p_(0.0),
    linearGenerator_(linearGeneratorModel::New(*this))
    
   
{
    
}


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

/*
void Foam::freePistonLinearGenerator::setElectricLoad()
{
    Cgf_ = Cgf0_;   
}
*/


void Foam::freePistonLinearGenerator::setGasSpringVolume()
{
    if(V0GasSpring_ < 0)
    {
        const fvMesh& mesh = this->lookupObject<fvMesh>("region0");  
        scalar vol = gSum(mesh.V());



            scalar angleOfSector = 0;
            scalar nSectors = 1;

            bool foundCyclics = false;

            forAll(mesh.boundary(), patchi)
            {
                if(!foundCyclics && isA<cyclicFvPatch>(mesh.boundary()[patchi]) && (mesh.boundary()[patchi].size() > 0) )
                {
                    foundCyclics = true;
                    if(mesh.boundary()[patchi].size() > 0)
                    {
                        vector n = mesh.boundary()[patchi].Sf()[0];
                        n /= mag(n);
                        angleOfSector = 2.0 * ::acos(mag(n.y()));
                    }
                }
            }

            forAll(mesh.boundary(), patchi)
            {
                if(!foundCyclics && isA<wedgeFvPatch>(mesh.boundary()[patchi]))
                {
                    foundCyclics = true;
                    if(mesh.boundary()[patchi].size() > 0)
                    {
                        vector n = mesh.boundary()[patchi].Sf()[0];
                        n /= mag(n);
                        angleOfSector = 2.0 * ::acos(mag(n.y()));
                    }
                }
            }



            reduce(foundCyclics, orOp<bool>());

            if(!foundCyclics)
            {
                angleOfSector = 2.0*constant::mathematical::pi;
            }
            
            scalar volFrac = angleOfSector /  (2.0*constant::mathematical::pi);


        V0GasSpring_ = cVolGasSpring_ * vol / volFrac;
        
        Info << "Initial gas spring volume is: " << V0GasSpring_ << endl;

        VGasSpring_ = V0GasSpring_;
    }
        

}

Foam::scalar Foam::freePistonLinearGenerator::pistonPosition(const scalar time) const
{
    
    if(time < this->value())
    {
        Info << "old theta =  " << time << "; p = " << oldPistonPosition_ << endl;       
        return oldPistonPosition_;
    }
    else
    {
    
        //if(this->foundObject<volScalarField>("p"))
        {
          
            const fvMesh& mesh = this->lookupObject<fvMesh>("region0");  


            scalar angleOfSector = 0;
            scalar nSectors = 1;

            bool foundCyclics = false;

            forAll(mesh.boundary(), patchi)
            {
                if(!foundCyclics && isA<cyclicFvPatch>(mesh.boundary()[patchi]) && (mesh.boundary()[patchi].size() > 0) )
                {
                    foundCyclics = true;
                    if(mesh.boundary()[patchi].size() > 0)
                    {
                        vector n = mesh.boundary()[patchi].Sf()[0];
                        n /= mag(n);
                        angleOfSector = 2.0 * ::acos(mag(n.y()));
                    }
                }
            }

            forAll(mesh.boundary(), patchi)
            {
                if(!foundCyclics && isA<wedgeFvPatch>(mesh.boundary()[patchi]))
                {
                    foundCyclics = true;
                    if(mesh.boundary()[patchi].size() > 0)
                    {
                        vector n = mesh.boundary()[patchi].Sf()[0];
                        n /= mag(n);
                        angleOfSector = 2.0 * ::acos(mag(n.y()));
                    }
                }
            }



            reduce(foundCyclics, orOp<bool>());

            if(!foundCyclics)
            {
                angleOfSector = 2.0*constant::mathematical::pi;
            }
            
            scalar volFrac = angleOfSector /  (2.0*constant::mathematical::pi);
            
            Info << "angle of sector is : " << angleOfSector << endl;
            
            Info << "FOUND P" << endl;
       
            const volScalarField& p =
            (mesh.lookupObject<volScalarField>("p"));
            
            scalar pistonArea = 0;
            scalar pistonForce = 0;
            
            label pistonPatchID = p.mesh().boundaryMesh().findPatchID("piston");
            
            const fvPatch& pistonPatch = p.mesh().boundary()[pistonPatchID];
            
            forAll(pistonPatch, facei)
            {
                pistonArea += pistonPatch.magSf()[facei]/volFrac;
                pistonForce +=  pistonPatch.magSf()[facei] * p.boundaryField()[pistonPatchID][facei]/volFrac;
            }            
         
            Info << "Cylinder gas force = " << pistonForce << endl;
            
            scalar gasSpringArea = pistonArea * cGasSpring_;
            scalar deltaVGasSpring = gasSpringArea * (-actualPistonPosition_);
            VGasSpring_ =  V0GasSpring_  +  deltaVGasSpring;

            Info << "Gas Spring Volume = " << VGasSpring_ << ", V0 = " << V0GasSpring_ << ", actualPistonPosition = " << actualPistonPosition_ << ", dv = " << deltaVGasSpring << endl;
            
            pGasSpring_ = p0Gas_ * pow((V0GasSpring_)/VGasSpring_, kGasSpring_);              
            
            Info << "Gas spring pressure = " << pGasSpring_ << ", p0Gas = " << p0Gas_ << ", Vol ratio = " << V0GasSpring_/VGasSpring_ << endl;
            
            scalar gasSpringForce = pGasSpring_ * gasSpringArea;

            Info << "Gas Spring force = " << gasSpringForce << endl;
            
            //scalar Ffric = -(Cf_ + Cgf_)*pistonVel_;
            scalar Ffric = -(Cf_)*pistonVel_;

            scalar timeVal_ = this->value() ;
            Fel_ = linearGenerator_->FGen(pistonVel_, timeVal_); 

	    e1_ = linearGenerator_->E1(actualPistonPosition_, pistonVel_);
	    
	    e2_ = linearGenerator_->E2(actualPistonPosition_, pistonVel_);
	    
	    e3_ = linearGenerator_->E3(actualPistonPosition_, pistonVel_);

	    i_ = linearGenerator_->C(actualPistonPosition_, pistonVel_, timeVal_);
	    
	    p_= linearGenerator_->Power(actualPistonPosition_, pistonVel_, timeVal_);

	    //if ( timeVal_ < 0.07 && actualPistonPosition_ < 0.08)
	    //{
		//Fel_ = 2853;
	    //} 
          
            scalar Ftot = -(gasSpringForce - pistonForce - Ffric - Fel_);

            Info << "Total force = " << Ftot << endl;
                    
            scalar deltaT = this->deltaTValue();
            
            scalar pistonVel0 = pistonVel_;
            
            pistonVel_ += Ftot/pistonMass()*deltaT;

            Info << "Actual piston velocity = " << pistonVel_ << endl;
            
            actualPistonPosition_ += pistonVel_*deltaT;

            Info << "Actual piston position = " << actualPistonPosition_ << endl;
                    
            oldPistonPosition_ = actualPistonPosition_;

            Info << "new theta =  " << time << "; p = " << actualPistonPosition_ << endl;
            
            return actualPistonPosition_;        
        }    
    }                                                           

}

Foam::scalar Foam::freePistonLinearGenerator::piston1Position(const scalar t) const
{
    return pistonPosition(t);
}

Foam::scalar Foam::freePistonLinearGenerator::piston2Position(const scalar t) const
{
    return -pistonPosition(t);
}


Foam::scalar Foam::freePistonLinearGenerator::pistonHeadDistance() const
{
    const fvMesh& mesh = this->lookupObject<fvMesh>("region0");  

    label pistonPatchID = mesh.boundaryMesh().findPatchID("piston");    
    label cylinderHeadID = mesh.boundaryMesh().findPatchID("cylinderHead");    

    scalar pistonPosition = -GREAT;
    scalar deckHeight = GREAT;

    if (pistonPatchID != -1)
    {
        if (mesh.boundary()[pistonPatchID].patch().localPoints().size())
        {
            pistonPosition =
                max(mesh.boundary()[pistonPatchID].patch().localPoints()).z();
        }
    }
    reduce(pistonPosition, maxOp<scalar>());

    if (cylinderHeadID != -1)
    {
        if (mesh.boundary()[cylinderHeadID].patch().localPoints().size())
        {
            deckHeight = min
            (
                mesh.boundary()[cylinderHeadID].patch().localPoints()
            ).z();
        }
    }
    reduce(deckHeight, minOp<scalar>());

    scalar H = deckHeight - pistonPosition;

    return H;

}
// ************************************************************************* //
