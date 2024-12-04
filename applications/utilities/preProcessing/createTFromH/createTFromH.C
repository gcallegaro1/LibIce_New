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

#include "cellSet.H"


// * * * * * * * * * * * * * * * Functions  * * * * * * * * * * * * * //

void getMeshSubset
(
    const word& cellSetName,
    const fvMesh& meshObject,
    DynamicList<label>& meshCellSubset   
)
{
    //- Set the meshObject subset
    cellSet currentSet(meshObject, cellSetName);
    
    meshCellSubset.clear();
    
    labelList region(meshObject.nCells(), 0);
    label subsetCount = 0;

    forAllConstIter(labelHashSet, currentSet, iter)
    {
        region[iter.key()] = 1;
        subsetCount++;
    }

    meshCellSubset.append(region);
    meshCellSubset.setSize(region.size());

    Info << "Created subset of " << subsetCount
         << " cells inside mesh of " << meshCellSubset.size()
         << " cells size." << endl;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #define CREATE_TIME createEngineTime.H
    #define CREATE_MESH createEngineDynamicMesh.H
    #define _isEngineSolver
    #define _nonReacting
    #define _localheatTransfer
    #define _splitHeatTransfer

    argList::addOption
    (
        "cellSet",
        "word",
        "create T from H only inside a subset of cells, specified as cellSet name"
    );
    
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
    
    
    // * * * *  Create cell subset of the mesh (if needed)
    
    DynamicList<label> meshSubset(0);
    List<bool> activeCell(rho.size(), true);      
    #include "createMeshSubset.H"



    // * * * *  Create reference to enthalpy in "thermo" object
    
    volScalarField& he = thermo.he();
    
    
    
    // * * * *  Read basic fields

    //- h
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

    //- rho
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
    
    //- rho*h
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
    
    //- rho*Z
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
    
    //- rho*U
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



    // * * * *  Modify fields
    
    //- h --> enthalpy in "thermo" object
    forAll(hMap, celli)
    {
        if(activeCell[celli])
        {
            he[celli] = rhohMap[celli]/rhoMap[celli];
        }
    }


    //- Create and modify species mass fractions Y
    //---> From mapped fields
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
            if(activeCell[celli])
            {
                Yi[celli] = rhoY[celli]/rhoMap[celli];
            }
        }
    }
    
    //---> Ensure species normalization
    forAll(rho, celli)
    {
        if(activeCell[celli])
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
    }


    //- Modify enthalpy on the basis of estimated T
    forAll(rho, celli)
    {
        if(activeCell[celli])
        {
            gasHThermoPhysics cellGas = 0.0 * gasProperties[0];
            forAll(Y, ns)
            {
                cellGas += Y[ns][celli] * gasProperties[ns];
            }
            scalar Tcell = p[celli]  / (constant::thermodynamic::RR / cellGas.W()) / rhoMap[celli]; 
            he[celli] = cellGas.Hs(p[celli], Tcell);  
        }      
    }
    
    //- Update T on the basis of the modified enthalpy
    //---> Create a T field where only cells inside the active domain
    //     are modified
    volScalarField TModified = T;
    
    //---> Update T field
    thermo.correct();
    
    //---> Modify T values on TModified field
    forAll(TModified, celli)
    {
        if(activeCell[celli])
        {
            TModified[celli] = T[celli];
        }
    }
    
    
    //- Update rho on the basis of the modified enthalpy (necessary???)
    //---> Backup of rho field
    volScalarField rhoBackup = rho;
    
    //---> Update rho field
    rho = thermo.rho();
    
    //---> Restore initial rho value on non-active domain
    forAll(rho, celli)
    {
        if(!activeCell[celli])
        {
            rho[celli] = rhoBackup[celli];
        }
    } 
    
      
    //- Z
    forAll(rhoZMap, celli)
    {
        if(activeCell[celli])
        {
            //he[celli] = hMap[celli];
            Z[celli] = rhoZMap[celli]/rhoMap[celli];
        }
    }


    //- U
    forAll(rhoUMap, celli)
    {
        if(activeCell[celli])
        {
            //he[celli] = hMap[celli];
            U[celli] = rhoUMap[celli]/rhoMap[celli];
        }
    }
    
    


    // * * * *  Write fields
    
    Info << nl << "Writing fields:" << endl;
    
    forAll(Y, ns)
    {
        Info << "--> " << Y[ns].name() << ": max = " << max(Y[ns]).value() << ", min = " << min(Y[ns]).value() << endl;
        Y[ns].write();
    }
    
    Info << "--> T: max = " << max(TModified).value() << ", min = " << min(TModified).value() << endl;
    Info << "--> Z: max = " << max(Z).value() << ", min = " << min(Z).value() << endl;
    Info << "--> U: max = " << max(U).value() << ", min = " << min(U).value() << endl;
    
    TModified.write();
    Z.write();
    U.write();
    
    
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

    forAll(activeCell, celli)
    {
        if(activeCell[celli])
        {
            massTot += mesh.V()[celli]*rho[celli];
            volTot += mesh.V()[celli];
            fuelTot += mesh.V()[celli]*rho[celli]*Z[celli];
        }
    }

    if(calcOnCellSet)
    {
        Info << nl << "Inside the cellSet called '" << cellSetName << "':" << endl;
    }
    else
    {
        Info << nl << "Inside the complete mesh volume:" << endl;
    }
    
    Info << "--> Total mass is : " << massTot << " kg" << endl;
    Info << "--> Total volume is : " << volTot << " m3" << endl;
    Info << "--> Total fuel is : " << fuelTot << " kg" << endl;
    
    if(!calcOnCellSet)
    {
        Info << "--> Total fuel with 'domainIntegrate' is : " << fvc::domainIntegrate(rho*Z).value() << " kg" << endl;
    }
        
    // * * * * *
    

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
