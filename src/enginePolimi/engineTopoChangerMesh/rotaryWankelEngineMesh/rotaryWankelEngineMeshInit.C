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
#include "interpolateXY.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void rotaryWankelEngineMesh::addZones()
{

    if
    (
        pointZones().size() > 0
     || faceZones().size() > 0
     || cellZones().size() > 0
    )
    {

        Info<< "void rotaryWankelEngineMesh::addZones() : "
            << "Zones already present.  Skipping."
            << endl;

        return;
    }

}

void rotaryWankelEngineMesh::initp0gamma0()
{
    
    scalar angle = wankelTime_.theta();
    Info << "angle = " << angle << endl;
    Info << "pre gamma0 " << endl;
    
    gamma0_ = computeGamma();    
    Info << "pre gamma1 " << endl;
    
    // initialize gammaRotor and thetaRotor angles
    
    {

        scalar E = wankelTime_.E().value();
        scalar R = wankelTime_.Rr().value();
        scalar c = wankelTime_.clearance().value();

        scalar thetaInit = constant::mathematical::pi/6.0;
        scalar thetaEnd = constant::mathematical::pi/2.0;
        
        scalar deltaTheta = (thetaEnd-thetaInit)/geometryResolution_;
        
        forAll(gammaRotor_, gammai)
        {   
            thetaRotor_[gammai] = thetaInit + gammai*deltaTheta;
                              
            scalar T1x =  R*cos(2.0*thetaRotor_[gammai]);
            scalar T2x = 3.0*sqr(E)/(2.0*R) * (cos(8.0*thetaRotor_[gammai]) - cos(4.0*thetaRotor_[gammai]));  
            scalar T3x = E*sqrt
            (
                1.0 - 9*sqr(E/R)*sqr(sin(3.0*thetaRotor_[gammai]))
            )
            *
            (cos(5.0*thetaRotor_[gammai]) + cos(thetaRotor_[gammai]));
            
            scalar x0 = T1x + T2x + T3x;
                
            scalar T1z =  R*sin(2.0*thetaRotor_[gammai]);
            scalar T2z = 3.0*sqr(E)/(2.0*R) * (sin(8.0*thetaRotor_[gammai]) + sin(4.0*thetaRotor_[gammai]));  
            scalar T3z = E*sqrt
            (
                1.0 - 9*sqr(E/R)*sqr(sin(3.0*thetaRotor_[gammai]))
            )
            *
            (sin(5*thetaRotor_[gammai]) - sin(thetaRotor_[gammai]));

            scalar z0 = T1z + T2z + T3z;

            scalar thetaRot = 0.0;
            
            scalar xPos = -E*cos(thetaRot) + x0*cos(thetaRot/3.0) + z0*sin(thetaRot/3.0);
            scalar zPos = E*sin(thetaRot) - x0*sin(thetaRot/3.0) +  z0*cos(thetaRot/3.0);
                        
            scalar tanGamma = zPos/(xPos+SMALL);

            gammaRotor_[gammai] = atan(tanGamma);          
            if(gammaRotor_[gammai] < 0.0)
            {
                gammaRotor_[gammai] = constant::mathematical::pi + gammaRotor_[gammai];     
            }

            //Info << "rotorx" << token::TAB << xPos << token::TAB << "rotory" << token::TAB << zPos <<  ", tanGamma = " << tanGamma << ", gamma = " << atan(tanGamma) << endl;
            //Info << "rotorx" << token::TAB << xPos << token::TAB << "rotory" << token::TAB << zPos << endl;            
            Info << "rotorx" << token::TAB << xPos << token::TAB << "rotory" << token::TAB << zPos << token::TAB <<  thetaRotor_[gammai] << token::TAB <<  gammaRotor_[gammai] << endl;            



        }    

        thetaInit = constant::mathematical::pi;
        thetaEnd = 3.0*constant::mathematical::pi;
        
        deltaTheta = (thetaEnd-thetaInit)/geometryResolution_;
        
        forAll(gammaStator_, gammai)
        {   
            thetaStator_[gammai] = thetaInit + gammai*deltaTheta;

            scalar x0 = E*cos(thetaStator_[gammai])+(R+c)*cos(thetaStator_[gammai]/3.0);
            scalar z0 = E*sin(thetaStator_[gammai])+(R+c)*sin(thetaStator_[gammai]/3.0);

            scalar tanGamma = z0/(x0+SMALL);
            
            gammaStator_[gammai] = atan(tanGamma);          
            if(gammaStator_[gammai] < 0.0)
            {
                gammaStator_[gammai] = constant::mathematical::pi + gammaStator_[gammai];     
            }

            Info << "statorx" << token::TAB << x0 << token::TAB << "statory" << token::TAB << z0 << endl;

        }            
        
    }

    forAll(gammaStator_, gammai)
    {
        Info << "gammaStator" << token::TAB << gammaStator_[gammai] << token::TAB << "thetaStator" << token::TAB << thetaStator_[gammai] << endl;
    }
    
    forAll(gammaRotor_, gammai)
    {
        Info << "gammaRotor" << token::TAB << gammaRotor_[gammai] << token::TAB << "thetaRotor" << token::TAB << thetaRotor_[gammai] << endl;
    }
    

}

scalarField rotaryWankelEngineMesh::computeGamma()
{

    scalarField gamma(points().size(), 0);
    
    //scalar angle = wankelTime_.theta();
    
    forAll(points(), pointI)
    {
        scalar xp = points()[pointI].x(); 
        scalar zp = points()[pointI].z();
        
        scalar lp = sqrt(sqr(xp) + sqr(zp));


        
        if(zp > 0.0)
        {
            gamma[pointI] = ::acos(xp/lp);
        }
        else 
        {
            gamma[pointI] = constant::mathematical::pi + ::acos(mag(xp)/lp);
        }

        Info << "xp = " << xp << ", zp = " << zp << ", lp = " << lp << ", gamma = " <<  gamma[pointI] <<  endl;

    }    
    Info << "gamma[0] = " << gamma[0] << endl;
    
    return gamma;

}

vector rotaryWankelEngineMesh::rotorPoint(const vector& innerPoint, scalar thetaGeom, scalar curTheta)
{

    Info << "rotaryWankelEngineMesh::rotorPoint, thetaGeom = " << thetaGeom << ", curTheta = " << curTheta << endl;

    vector curPoint(vector::zero);
    scalar E = wankelTime_.E().value();
    scalar R = wankelTime_.Rr().value();
    scalar c = wankelTime_.clearance().value();
        
    scalar thetaInterp = interpolateXY(thetaGeom, gammaRotor_, thetaRotor_);
    Info << "thetaInterp = " << thetaInterp << ", thetaGeom = " << thetaGeom << ", curTheta = " << curTheta << endl;

    //scalar thetaRotor = 0.50*thetaGeom;
    scalar thetaRotor = thetaInterp;
    
    curPoint.y() = innerPoint.y();
    
    scalar T1x =  R*cos(2.0*thetaRotor);
    scalar T2x = 3.0*sqr(E)/(2.0*R) * (cos(8.0*thetaRotor) - cos(4.0*thetaRotor));  
    scalar T3x = E*sqrt
    (
        1.0 - 9*sqr(E/R)*sqr(sin(3.0*thetaRotor))
    )
    *
    (cos(5*thetaRotor) + cos(thetaRotor));
    
    scalar x0 = T1x + T2x + T3x;
        
    scalar T1z =  R*sin(2.0*thetaRotor);
    scalar T2z = 3.0*sqr(E)/(2.0*R) * (sin(8.0*thetaRotor) + sin(4.0*thetaRotor));  
    scalar T3z = E*sqrt
    (
        1.0 - 9.0*sqr(E/R)*sqr(sin(3.0*thetaRotor))
    )
    *
    (sin(5*thetaRotor) - sin(thetaRotor));

    scalar z0 = T1z + T2z + T3z;

    curPoint.x() = -wankelTime_.E().value()*cos(curTheta) + x0*cos(curTheta/3.0) + z0*sin(curTheta/3.0);
    curPoint.z() = wankelTime_.E().value()*sin(curTheta) - x0*sin(curTheta/3.0) +  z0*cos(curTheta/3.0);
    
    Info << "px = " << curPoint.x() << ", pz = " << curPoint.z() << endl;

    return curPoint;
       
}


vector rotaryWankelEngineMesh::statorPoint(const vector& innerPoint, scalar theta)
{

    scalar E = wankelTime_.E().value();
    scalar R = wankelTime_.Rr().value();
    scalar c = wankelTime_.clearance().value();

    scalar thetaStator = interpolateXY(theta, gammaStator_, thetaStator_);
    
    Info << "statorPoint: theta = " << theta << ", thetaStator = " << thetaStator << endl;
    
    vector curPoint(vector::zero);
    curPoint.y() = innerPoint.y();
    
    curPoint.x() = E*cos(thetaStator)+(R+c)*cos(thetaStator/3.0);
    curPoint.z() = E*sin(thetaStator)+(R+c)*sin(thetaStator/3.0);
    
    return curPoint;
                     
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
