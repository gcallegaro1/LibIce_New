/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 1991-2005 OpenCFD Ltd.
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

Application
    dieselFoam

Description
    Diesel engine spray and combustion code.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "engineTime.H"
#include "engineTopoChangerMesh.H"
#include "Switch.H"
#include "OFstream.H"
#include "wallFvPatch.H"
#include "bound.H"
#include "processorPolyPatch.H"
#include "timeSelector.H"
#include "pimpleControl.H"
#include "crankConRod.H"

#include "momentumTransportModel.H"
#include "fluidThermophysicalTransportModel.H"

//#include "argList.H"
//#include "IFstream.H"
#include <sys/types.h>
#include <sys/stat.h>
#include <iostream>
#include <string>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "auxiliaryFunctions.H"

int main(int argc, char *argv[])
{

    argList::addBoolOption("noTurb", "do not initialize turbulent fields");
    
#   include "setRootCase.H"
#   include "createEngineTime.H"
#   include "createEngineDynamicMesh.H"

#   include "createFields.H"
    
    if (orthogonalFlowDecomposition)
    {
        Info << endl;
        Info << ">> Initializing flow field with orthogonal flow decomposition (swirl, tumble and cross-tumble)." << endl;
        
        if (isTumble)
        {
            Info << "Computing tumble flow-field" << endl;
            #include "computeFirstGuessTumble.H"
            #include "adaptTumbleFlow.H"
        }
        
        if (isSwirl)
        {
            Info << "Computing swirl flow-field" << endl;
            #include "computeSwirlFlow.H"
        }
        
        #include "computeCrossTumbleFlow.H"
        
        //Superimpose the three field components:
        forAll(mesh.C(), celli)
        {
            U[celli] = vector::zero;

            //Set swirl
            U[celli] += Usw[celli];

            //Set tumble
            U[celli] += Utum[celli];

            //Set cross-tumble
            U[celli] += Uctum[celli];
        }
        
        Info << "Done." << endl;
        Info << endl;
    }
    else
    {
        #include "computeSwirlFlow.H"
        forAll(mesh.C(), celli)
        {
            U[celli] = Usw[celli];
        }
    }

    #include "rescaleKineticEnergy.H"
    
    if (applyPistonFlowField)
    {
        #include "computePistonFlowField.H"
        
        forAll(mesh.C(), celli)
        {
            U[celli] += Upist[celli];
        }
    }
    
    if(zeroVelInCrevices)
    {
        #include "setZeroVelocityInCrevice.H"
    }
    
    // Computing maximum flow speed
    {
        scalar Umax(0.0);
        forAll(U, celli)
        {
            Umax = ::max(Umax, ::mag(U[celli]));
        }
        
        Info<< "Umax = " << Umax << endl;
    }
    
    
    Info << "Final tumble ratio: "<<computeTumbRatio(mesh, xTtum, yTtum, tumbleCenter, zTtum, pistonRadius, creviceMaxZ, U, rpm.value(), computeTumbleOnPlane) << endl;
    
    
    #include "setTurbulence.H"
    
    // Writing U field:
    U.correctBoundaryConditions();
    U.write();
    
    if (saveSingleComponentsOfVelocityField)
    {
        Upist.correctBoundaryConditions();
        Usw.correctBoundaryConditions();
        Utum.correctBoundaryConditions();
        Uctum.correctBoundaryConditions();
        
        Upist.write();
        Usw.write();
        Utum.write();
        Uctum.write();
    }
    
    Info<< "End\n" << endl;

    return(0);
}


// ************************************************************************* //
