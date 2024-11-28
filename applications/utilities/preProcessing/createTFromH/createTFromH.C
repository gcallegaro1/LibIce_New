/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2019 OpenFOAM Foundation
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

Application
    engineFoam

Description
    Transient solver for compressible, turbulent engine flow with a spray
    particle cloud.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "engineTime.H"
#include "engineTopoChangerMesh.H"


#include "fluidThermoMomentumTransportModel.H"
#include "psiReactionThermophysicalTransportModel.H"

#include "psiReactionThermo.H"

#include "radiationModel.H"
#include "SLGThermo.H"
#include "pimpleControl.H"
#include "pressureControl.H"
#include "fvOptions.H"
#include "thermoPhysicsTypes.H"

#include "crankConRod.H"
#include "freePiston.H"
#include "opposedFreePiston.H"

#include "LibICECFD.H"
#include "engineTimes.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #define CREATE_TIME createEngineTime.H
    #define CREATE_MESH createEngineDynamicMesh.H
    #define _isEngineSolver
    #define _nonReacting
    #define _localheatTransfer
    #define _splitHeatTransfer

    #include "postProcess.H"

    #include "addTimeStepControlOptions.H"

    #include "setRootCaseLists.H"
    #include "createEngineTime.H"

    #include "setLibICEStartEndTimes.H"

    #include "createEngineDynamicMesh.H"
    #include "createControl.H"
    #include "readEngineTimeControls.H"
    #include "createFields.H"
    #include "createFieldRefs.H"
    #include "compressibleCourantNo.H"
    #include "setInitialDeltaT.H"

    #include "setLibICEDeltaTOptions.H"

    #include "initContinuityErrs.H"
    #include "createRhoUfIfPresent.H"
    #include "startSummary.H"

    #include "readBasicCombustionProperties.H"

    #include "createGasProperties.H"

    #include "createZZ2.H"

    dictionary LibICEOutputSets
    (
        runTime.controlDict().subDict
        (
            "LibICEOutputSets"
        )
    );



    volScalarField hMap
    (
        IOobject
        (
            "hMap",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        ),
        mesh
    );

    volScalarField rhohMap
    (
        IOobject
        (
            "rhohMap",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        ),
        mesh
    );

    volScalarField rhoMap
    (
        IOobject
        (
            "rhoMap",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        ),
        mesh
    );

    volScalarField& he = thermo.he();

    forAll(hMap, celli)
    {
        //he[celli] = hMap[celli];
        he[celli] = rhohMap[celli]/rhoMap[celli];
    }

    forAll(Y, i)
    {
        volScalarField rhoY
        (
            IOobject
            (
                "rhoY"+Y[i].name(),
                runTime.timeName(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            ),
            mesh
        );

        volScalarField& Yi = Y[i];

        forAll(Yi, celli)
        {
            Yi[celli] = rhoY[celli]/rhoMap[celli];
        }
    }
    
    forAll(rho, celli)
    {
        scalar sumY = 0;
        forAll(Y, ns)
        {
            sumY += Y[ns][celli];
        }
        
        forAll(Y, ns)
        {
            Y[ns][celli] /= sumY;
        }       
       
    }

    forAll(rho, celli)
    {
        gasHThermoPhysics cellGas = 0.0 * gasProperties[0];
        forAll(Y, ns)
        {
            cellGas += Y[ns][celli] * gasProperties[ns];
        }
        scalar Tcell = p[celli]  / (constant::thermodynamic::RR / cellGas.W()) / rhoMap[celli]; 
        he[celli] = cellGas.Hs(p[celli], Tcell);        
    }


    forAll(Y, ns)
    {
        Y[ns].write();
    }

    volScalarField rhoZMap
    (
        IOobject
        (
            "rhoZMap",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        ),
        mesh
    );
    

    forAll(rhoZMap, celli)
    {
        //he[celli] = hMap[celli];
        Z[celli] = rhoZMap[celli]/rhoMap[celli];
    }
    
    //Info << "MAP Total  fuel is : " << fvc::domainIntegrate(rhoMap*Z).value() << " kg" << endl;

    Z.write();



    thermo.correct();
    T.write();
    rho = thermo.rho();

    volVectorField rhoUMap
    (
        IOobject
        (
            "rhoUMap",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        ),
        mesh
    );
    

    forAll(rhoUMap, celli)
    {
        //he[celli] = hMap[celli];
        U[celli] = rhoUMap[celli]/rhoMap[celli];
    }
    
    //Info << "MAP Total  fuel is : " << fvc::domainIntegrate(rhoMap*Z).value() << " kg" << endl;

    U.write();


    word zoneName = LibICEOutputSets.lookup("outputZoneName");

    label outputZoneIndex = mesh.cellZones().findZoneID(zoneName);

    if(outputZoneIndex > -1)
    {    

        const cellZone& cz = mesh.cellZones()[outputZoneIndex];

        scalar massZone = 0.0;

        forAll(cz, ci)
        {
            label celli = cz[ci];
            massZone += mesh.V()[celli]*rho[celli];
        }

        Info << "Total cylinder mass is : " << massZone << " kg" << endl;


        massZone = 0.0;
        scalar volZone = 0.0;
        scalar fuelZone = 0.0;

        forAll(cz, ci)
        {
            label celli = cz[ci];
            massZone += mesh.V()[celli]*rho[celli];
            volZone += mesh.V()[celli];
            fuelZone += mesh.V()[celli]*rho[celli]*Z[celli];
        }

        Info << "Total cylinder mass is : " << massZone << " kg" << endl;
        Info << "Total cylinder volume is : " << volZone << " m3" << endl;
        Info << "Total cylinder fuel is : " << fuelZone << " kg" << endl;
        Info << "Total  fuel is : " << fvc::domainIntegrate(rho*Z).value() << " kg" << endl;
    
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
