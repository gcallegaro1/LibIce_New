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

#include "transformField.H"

#include "momentumTransportModel.H"
#include "fluidThermophysicalTransportModel.H"

//#include "argList.H"
//#include "IFstream.H"
#include <sys/types.h>
#include <sys/stat.h>
#include <iostream>
#include <string>
#include <complex>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "auxiliaryFunctions.H"

int main(int argc, char *argv[])
{
    #include "addDictOption.H"

    #include "setRootCase.H"
    #include "createEngineTime.H"
    #include "createEngineDynamicMesh.H"

    const word dictName(args[0] + "Dict");
    #include "setSystemMeshDictionaryIO.H"
    IOdictionary setEngineIVCflowDict(dictIO);

    #include "createFields.H"
    
    Info << endl;
    Info << "Initializing flow field with orthogonal flow decomposition (swirl, tumble and cross-tumble)." << endl << endl;
    
    // Swirl flow field
    if (swirlDict.lookup<Switch>("active"))
    {
        Info << "Computing swirl flow-field" << endl;
        #include "computeSwirlFlow.H"
    }

    // Tumble flow field
    if (tumbleDict.lookup<Switch>("active"))
    {
        Info << "Computing tumble flow-field" << endl;
        #include "computeTumbleFlow.H"
    }
    
    // Cross tumble flow field
    if (crossTumbleDict.lookup<Switch>("active"))
    {
        Info << "Computing cross-tumble flow-field" << endl;
        #include "computeCrossTumbleFlow.H"
    }

    //Superimpose the three field components:
    Info << "Superimposing the three components of the velocity field" << endl << endl;
    U += U_swirl;
    U += U_tumble;
    U += U_crossTumble;
    
    // Set the piston flow field
    if (setEngineIVCflowDict.lookup<Switch>("applyPistonFlowField"))
    {
        #include "computePistonFlowField.H"
        U += U_piston;
    }
    
    // Set turbulence
    #include "setTurbulence.H"
    
    // Writing U field:
    U.correctBoundaryConditions();
    U.write();
    
    if (setEngineIVCflowDict.lookupOrDefault("saveSingleComponentsOfVelocityField", Switch(false)))
    {
        U_piston.correctBoundaryConditions();
        U_swirl.correctBoundaryConditions();
        U_tumble.correctBoundaryConditions();
        U_crossTumble.correctBoundaryConditions();
        
        U_piston.write();
        U_swirl.write();
        U_tumble.write();
        U_crossTumble.write();
    }
    
    Info<< "End.\n" << endl;
    
    return(0);
}


// ************************************************************************* //
