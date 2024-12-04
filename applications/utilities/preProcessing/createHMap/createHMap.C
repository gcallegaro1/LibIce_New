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

    #include "readMeshFluxOptions.H"
    #include "readTotalEnergyOptions.H"
    
    dictionary LibICEOutputSets
    (
        runTime.controlDict().subDict
        (
            "LibICEOutputSets"
        )
    );
    
    // * * * *  Create reference to enthalpy in "thermo" object
    
    volScalarField& he = thermo.he();
    
    
    // * * * *  Create basic fields

    //- rho
    volScalarField rhoMap
    (
        IOobject
        (
            "rhoMap",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimDensity, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    //- h
    volScalarField hMap
    (
        IOobject
        (
            "hMap",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimEnergy/dimMass, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );
    
    //- rho*h
    volScalarField rhohMap
    (
        IOobject
        (
            "rhohMap",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimDensity*dimEnergy/dimMass, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    //- rho*Z
    volScalarField rhoZMap
    (
        IOobject
        (
            "rhoZMap",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimDensity, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );
    
    //- rho*U
    volVectorField rhoUMap
    (
        IOobject
        (
            "rhoUMap",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedVector("zero", dimVelocity, vector::zero),
        zeroGradientFvPatchVectorField::typeName
    );


    // * * * *  Modify fields
    
    //- rho
    forAll(rhoMap, celli)
    {
        rhoMap[celli] = rho[celli];
    }


    //- h --> enthalpy in "thermo" object
    forAll(hMap, celli)
    {
        hMap[celli] = he[celli];
    }

    hMap.correctBoundaryConditions();


    //- rho*h --> enthalpy in "thermo" object
    forAll(rhohMap, celli)
    {
        rhohMap[celli] = rho[celli]*he[celli];
    }

    rhohMap.correctBoundaryConditions();

    
    //- rho*Z
    forAll(rhoZMap, celli)
    {
        rhoZMap[celli] = rho[celli]*Z[celli];
    }

    rhoZMap.correctBoundaryConditions();

    
    //- rho*U
    forAll(rhoUMap, celli)
    {
        rhoUMap[celli] = rho[celli]*U[celli];
    }

    rhoUMap.correctBoundaryConditions();

    
    
    Info << nl << "Writing fields:" << endl;
    
    
    //- Create, modify and write species mass fractions Y
    forAll(Y, i)
    {
        volScalarField rhoY
        (
            IOobject
            (
                "rhoY"+Y[i].name(),
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar("zero", dimDensity, 0.0),
            zeroGradientFvPatchScalarField::typeName
        );

        volScalarField& Yi = Y[i];

        forAll(rhoY, celli)
        {
            rhoY[celli] = rho[celli]*Y[i][celli];
        }

        rhoY.correctBoundaryConditions();

        Info << "--> " << rhoY.name() << ": max = " << max(rhoY).value() << ", min = " << min(rhoY).value() << endl;
        rhoY.write();
    }
    
    
    
    
    // * * * *  Write fields
    
    
    Info << "--> rhoMap: max = " << max(rhoMap).value() << ", min = " << min(rhoMap).value() << endl;
    Info << "--> hMap: max = " << max(hMap).value() << ", min = " << min(hMap).value() << endl;
    Info << "--> rhohMap: max = " << max(rhohMap).value() << ", min = " << min(rhohMap).value() << endl;
    Info << "--> rhoZMap: max = " << max(rhoZMap).value() << ", min = " << min(rhoZMap).value() << endl;
    Info << "--> rhoUMap: max = " << max(rhoUMap).value() << ", min = " << min(rhoUMap).value() << endl;
    
    
    rhoMap.write();
    hMap.write();
    rhohMap.write();
    rhoZMap.write();
    rhoUMap.write();
    
    
    
        
    // * * * *  Info on outputZoneName
    
    word zoneName = LibICEOutputSets.lookup("outputZoneName");

    label outputZoneIndex = mesh.cellZones().findZoneID(zoneName);

    if(outputZoneIndex > -1)
    {    

        const cellZone& cz = mesh.cellZones()[outputZoneIndex];

        scalar massZone = 0.0;
        scalar volZone = 0.0;
        scalar fuelZone = 0.0;

        forAll(cz, ci)
        {
            label celli = cz[ci];
            massZone += mesh.V()[celli]*rho[celli];
            volZone += mesh.V()[celli];
            fuelZone += mesh.V()[celli]*rho[celli]*Z[celli];
        }

        Info << nl << "Inside the zone called '" << zoneName << "':" << endl;
        Info << "--> Total mass is : " << massZone << " kg" << endl;
        Info << "--> Total volume is : " << volZone << " m3" << endl;
        Info << "--> Total fuel is : " << fuelZone << " kg" << endl;  
    }
    
    
    
    // * * * *  Info on overall active domain
    
    scalar massTot = 0.0;
    scalar volTot = 0.0;
    scalar fuelTot = 0.0;

    forAll(rho, celli)
    {
        massTot += mesh.V()[celli]*rho[celli];
        volTot += mesh.V()[celli];
        fuelTot += mesh.V()[celli]*rho[celli]*Z[celli];
    }

    Info << nl << "Inside the complete mesh volume:" << endl;
    
    Info << "--> Total mass is : " << massTot << " kg" << endl;
    Info << "--> Total volume is : " << volTot << " m3" << endl;
    Info << "--> Total fuel is : " << fuelTot << " kg" << endl;
    Info << "--> Total fuel with 'domainIntegrate' is : " << fvc::domainIntegrate(rho*Z).value() << " kg" << endl;
        
    // * * * * *
    
    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
