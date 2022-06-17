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

#include "rotaryWankelEngineMesh.H"
#include "addToRunTimeSelectionTable.H"
#include "fvcMeshPhi.H"
#include "surfaceInterpolate.H"
#include "unitConversion.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

defineTypeNameAndDebug(rotaryWankelEngineMesh, 0);

addToRunTimeSelectionTable(engineTopoChangerMesh, rotaryWankelEngineMesh, IOobject);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

rotaryWankelEngineMesh::rotaryWankelEngineMesh
(
    const IOobject& io,
    bool addZonesAndMods
)
:
    engineTopoChangerMesh(io),
    rotor_(*this, engTime().engineDict().subDict("wankelRotor")),
    p0_(points()),
    gamma0_(points().size(), 0.0),
    wankelTime_(dynamic_cast<const rotaryWankel&>(engTime())),
    geometryResolution_(readLabel(engTime().engineDict().lookup("geometryResolution"))),
    gammaRotor_(geometryResolution_ + 1, 0.0),
    thetaRotor_(geometryResolution_ + 1, 0.0),
    gammaStator_(geometryResolution_ + 1, 0.0),
    thetaStator_(geometryResolution_ + 1, 0.0)
    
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
    Info << "statorIndex = " << statorIndex_ << ", name = " << rotor_.statorPatchID().name()<< endl;    

    reduce(foundRotor, orOp<bool>());
    reduce(foundStator, orOp<bool>());

    if (!foundRotor)
    {
        FatalErrorIn("engineMesh::engineMesh(const IOobject& io)")
            << "cannot find rotor patch"
            << exit(FatalError);
    }

    if (!foundStator)
    {
        FatalErrorIn("engineMesh::engineMesh(const IOobject& io)")
            << "cannot find stator patch"
            << exit(FatalError);
    }
    
    Info << "pre init" << endl;
    
    initp0gamma0();

    Info << "post init" << endl;

}



// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

rotaryWankelEngineMesh::~rotaryWankelEngineMesh()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool rotaryWankelEngineMesh::update()
{
    
    
    scalar curTheta = wankelTime_.theta(); 
    
    Info << "updating mesh at " << curTheta << endl;
    
    pointField newPoints(points()); 

    scalarField curGamma(computeGamma()); 
    scalarField initGamma = curGamma - degToRad(curTheta);
    
    forAll(newPoints, pointI)
    {
     
        vector rC = rotor_.cs().origin();   
        
        scalar curR = ::sqrt
                        (
                            sqr(points()[pointI].x() - rC.x()) 
                            +  
                            sqr(points()[pointI].z() - rC.z())
                        );
        
        { 
            Info << "curGamma = " << curGamma[pointI] << ", initGamma = " << initGamma[pointI] << endl;
            
            scalar thetaRad = degToRad(curTheta);
            scalar dThetaRad = degToRad(engTime().deltaTheta());

            //vector ps(statorPoint(points()[pointI], curGamma[pointI] + dThetaRad));                
            //vector pso(statorPoint(points()[pointI], curGamma[pointI] ));

            vector ps(statorPoint(points()[pointI], curGamma[pointI] - degToRad(curTheta)/2.0));                
            vector pso(statorPoint(points()[pointI], curGamma[pointI] ));

            vector pr(rotorPoint(points()[pointI], curGamma[pointI], thetaRad ));
            vector pro(rotorPoint(points()[pointI], curGamma[pointI], thetaRad - dThetaRad));

            Info << "rotorPoint: initGamma = " << initGamma[pointI] << ", thetaRad = " << thetaRad << ", dthetaRad = " << dThetaRad << endl;          

            Info << "ps = " << ps << ", ps0 = " << pso << ", pt = " << points()[pointI] << ", Gamma = " << 180. / constant::mathematical::pi *  curGamma[pointI]  << endl;
            Info << "pr = " << pr << ", pr0 = " << pro << ", pt = " << points()[pointI] << ", Gamma = " << 180. / constant::mathematical::pi *  initGamma[pointI]  << endl;
            
            Info << "tanThetaP = " <<  points()[pointI].z() /  points()[pointI].x() << ", tanThetaS = " << pso.z()/pso.x() << endl;
                        
            scalar rps = sqrt(sqr(pso.x()) + sqr(pso.z())) ;
            scalar rpr = sqrt(sqr(pro.x()) + sqr(pro.z())) ;            
            scalar curR = sqrt(sqr(points()[pointI].x()) + sqr(points()[pointI].z())) ;                         
                        
            //scalar w1 = mag(rps-curR)/mag(rpr-rps);
            scalar w1 = mag(curR - rpr)/mag(rps-rpr);

            Info << "rps = " << rps << ", rpr = " << rpr << ", curR = " << curR << ", w1 = " << w1 << endl;
            //scalar w2 = mag(rpr-curR)/mag(rpr-rps);                                    
            
            vector displ = (1.0 - w1)*(pr-pro) + w1*(ps-pso);         

            //vector displ = (1.0 - w1)*(pr-pro);         
            
            Info << "dps = " << mag(ps-pso) << ", dpr = " << mag(pr-pro) << ", displ = "  << mag(displ)  << endl;
            Info << "dps = " << ps-pso << ", dpr = " << pr-pro << ", displ = "  << displ  << endl;
            
            newPoints[pointI] += displ;   

        }
        
    }    
    
    movePoints(newPoints);

    return false;    
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
