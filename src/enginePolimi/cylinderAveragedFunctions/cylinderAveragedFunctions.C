/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011 OpenFOAM Foundation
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

Namespace


Description




Description


SourceFiles


\*---------------------------------------------------------------------------*/

#include "cylinderAveragedFunctions.H"


namespace Foam
{

    scalar cylinderWeightedAverage
    (
        const volScalarField& f,  
        word cylinderOutputCellsName
    )
    {
        
        const fvMesh& mesh = f.mesh();

        label cylinderZoneID = -1;

        if(mesh.cellZones().findZoneID(cylinderOutputCellsName) > -1)
        {
            cylinderZoneID = mesh.cellZones().findZoneID(cylinderOutputCellsName);

            const labelList& cylinderOutputAddressing =
                            mesh.cellZones()[cylinderZoneID];

            return cylinderWeightedAverage(f, cylinderOutputAddressing);

        }
        else
        {
            return f.weightedAverage(mesh.V()).value();
        }
        
    }


    scalar cylinderMassWeightedAverage
    (
        const volScalarField& f, 
        const volScalarField& rho, 
        word cylinderOutputCellsName
    )
    {
        
        const fvMesh& mesh = f.mesh();

        label cylinderZoneID = -1;

        if(mesh.cellZones().findZoneID(cylinderOutputCellsName) > -1)
        {
            cylinderZoneID = mesh.cellZones().findZoneID(cylinderOutputCellsName);

            const labelList& cylinderOutputAddressing =
                            mesh.cellZones()[cylinderZoneID];

            return cylinderMassWeightedAverage(f, rho, cylinderOutputAddressing);

        }
        else
        {
            return(fvc::domainIntegrate(rho*f).value()/fvc::domainIntegrate(rho).value());
        }

    }

    scalar cylinderVolume
    (
        const fvMesh& mesh,
        word cylinderOutputCellsName
    )
    {

        label cylinderZoneID = -1;

        if(mesh.cellZones().findZoneID(cylinderOutputCellsName) > -1)
        {
        
            cylinderZoneID = mesh.cellZones().findZoneID(cylinderOutputCellsName);

            const labelList& cylinderOutputAddressing =
                            mesh.cellZones()[cylinderZoneID];

            return cylinderVolume(mesh, cylinderOutputAddressing);

        }
        else
        {
            return gSum(mesh.V());
        }

    }


    scalar cylinderIntegrate
    (
        const volScalarField& f,  
        word cylinderOutputCellsName
    )
    {
        
        const fvMesh& mesh = f.mesh();

        label cylinderZoneID = -1;

        if(mesh.cellZones().findZoneID(cylinderOutputCellsName) > -1)
        {
            cylinderZoneID = mesh.cellZones().findZoneID(cylinderOutputCellsName);

            const labelList& cylinderOutputAddressing =
                            mesh.cellZones()[cylinderZoneID];

            return cylinderIntegrate(f, cylinderOutputAddressing);

        }
        else
        {
            return(fvc::domainIntegrate(f).value());
        }
        
    }


    scalar cylinderOldVolume
    (
        const fvMesh& mesh,
        word cylinderOutputCellsName
    )
    {

        label cylinderZoneID = -1;

        if(mesh.cellZones().findZoneID(cylinderOutputCellsName) > -1)
        {
            cylinderZoneID = mesh.cellZones().findZoneID(cylinderOutputCellsName);

            const labelList& cylinderOutputAddressing =
                            mesh.cellZones()[cylinderZoneID];

            return cylinderOldVolume(mesh, cylinderOutputAddressing);
            
        }
        else
        {
            return(gSum(mesh.V0()));
        }


    }

//  same functions but directly using a labelList

    scalar cylinderWeightedAverage
    (
        const volScalarField& f,  
        const labelList& cylinderCells
    )
    {
        
        const fvMesh& mesh = f.mesh();

        const labelList& cylinderOutputAddressing = cylinderCells;
              
        
        scalar fAvg = 0;
        scalar totVol = 0;            

        forAll(cylinderOutputAddressing, i)
        {
            label curCell = cylinderOutputAddressing[i];                
            totVol += mesh.V()[curCell];
            fAvg += f[curCell]*mesh.V()[curCell];                        
        }                
        
        reduce(fAvg, sumOp<scalar>()); 
        reduce(totVol, sumOp<scalar>()); 
        
        return fAvg/totVol;
        
    }


    scalar cylinderMassWeightedAverage
    (
        const volScalarField& f, 
        const volScalarField& rho, 
        const labelList& cylinderCells
    )
    {
        
        const fvMesh& mesh = f.mesh();

        const labelList& cylinderOutputAddressing = cylinderCells;       
        
        scalar fAvg = 0;
        scalar totMass = 0;            

        forAll(cylinderOutputAddressing, i)
        {
            label curCell = cylinderOutputAddressing[i];                
            totMass += rho[curCell]*mesh.V()[curCell];
            fAvg += rho[curCell]*f[curCell]*mesh.V()[curCell];                        
        }                
        
        reduce(fAvg, sumOp<scalar>()); 
        reduce(totMass, sumOp<scalar>()); 
        
        return fAvg/totMass;
        
    }

    scalar cylinderVolume
    (
        const fvMesh& mesh,
        const labelList& cylinderCells
    )
    {

        label cylinderZoneID = -1;

        const labelList& cylinderOutputAddressing = cylinderCells;       
        
        
        scalar totVol = 0;            

        forAll(cylinderOutputAddressing, i)
        {
            label curCell = cylinderOutputAddressing[i];                
            totVol += mesh.V()[curCell];
        }                
        
        reduce(totVol, sumOp<scalar>()); 
        
        return totVol;        

    }


    scalar cylinderIntegrate
    (
        const volScalarField& f,  
        const labelList& cylinderCells
    )
    {
        
        const fvMesh& mesh = f.mesh();

        label cylinderZoneID = -1;

        const labelList& cylinderOutputAddressing = cylinderCells;       
        
        scalar fIntegral = 0;

        forAll(cylinderOutputAddressing, i)
        {
            label curCell = cylinderOutputAddressing[i];                
            fIntegral += f[curCell]*mesh.V()[curCell];                        
        }                
        
        reduce(fIntegral, sumOp<scalar>()); 
        
        return fIntegral;
        
    }


    scalar cylinderOldVolume
    (
        const fvMesh& mesh,
        const labelList& cylinderCells
    )
    {

        label cylinderZoneID = -1;

        const labelList& cylinderOutputAddressing = cylinderCells;       
        
        
        scalar totVol = 0;            

        forAll(cylinderOutputAddressing, i)
        {
            label curCell = cylinderOutputAddressing[i];                
            totVol += mesh.V0()[curCell];
        }                
        
        reduce(totVol, sumOp<scalar>()); 
        
        return totVol;        

    }





}
