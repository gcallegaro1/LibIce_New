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


#include "psiReactionThermo.H"
#include "radiationModel.H"
#include "SLGThermo.H"
#include "pimpleControl.H"
#include "fvOptions.H"

#include "thermoPhysicsTypes.H"
#include "crankConRod.H"
#include "freePiston.H"

#include "liquidMixtureProperties.H" 

//aggiunte flwPath
#include "multiCycleEngineTime.H" 
#include "crankConRod.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::validOptions.insert("startTime", "field name"); 
    
    argList::addOption
    (
        "writeFields", 
        "list",
        "specify a list of fields to be written, if not already available. Eg, '(rho U lambda)'"
    );

    argList::addBoolOption
    (
        "noFuelAnalysis", 
        "avoid to perform fuel distribution analysis"
    );
    
    argList::addOption
    (
        "fullMeshAfterIVC", 
        "IVC",
        "consider the complete mesh as cylinder, after IVC. Specify the IVC value."
    );

    #   include "addTimeOptions.H" //Davide
    #   include "setRootCase.H" 
    #   include "createEngineTime.H" 

    #   include "createFullCyclesTime.H" 

    instantList Times = timeSelector::select0(runTime, args);

    #   include "checkTimeOptions.H" 
    #   include "readInCylinderData.H" 


    wordList fieldsToWrite;
    if (args.optionFound("writeFields"))
    {
        fieldsToWrite = readList<word>(args.optionLookup("writeFields")());
        Info<< "User wants to write the following fields: " << fieldsToWrite << endl;
    } 

    if (args.optionFound("noFuelAnalysis"))
    {
        Info<< "Fuel distribution analysis will be skipped" << endl;
    }
    
    scalar IVC = GREAT;
    if (args.optionReadIfPresent("fullMeshAfterIVC", IVC))
    {
        Info<< "The complete mesh will be considered as cylinder region after IVC = " << IVC << endl;
    }
    
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info << "\nStarting time loop\n" << endl;

    fileName path = args.rootPath()+"/"+args.globalCaseName();
    
    //-- Generate ouput files
    
    OFstream chargeMotions(path+"/"+"chargeMotions.out");
    OFstream chargeMotionsCorr(path+"/"+"chargeMotionsCorr.out");
    OFstream inhomog(path+"/inhomog.out");
    OFstream FlowCyl(path+"/massFlow.out");
    OFstream avCyl(path+"/average.out");

    OFstream chargeMotionsKinEnCylinder(path+"/chargeMotionsKinEnCyl.out");
    OFstream kEpsKUuPCyl(path+"/kEpsKUuP.out");
    OFstream baricenterInerRadii(path+"/baricenterInerRadii.out");
    
    wordList flowPatches(0);
    flowPatches = wordList(engineControlDict.lookup("massFlowPatches")); //GGG quando legge engineControlDict?

    #include "createHeader.H"

    dimensionedScalar rpmValue("great", dimless/dimTime, GREAT);

    if(isA<crankConRod>(runTime))
    {
    
        crankConRod& cCR = static_cast<crankConRod&>(runTimePtr());
        rpmValue = cCR.rpm();
        
    }
    
    forAll(Times, timeI)
    {
    
        runTime.setTime(Times[timeI], timeI);

        Info<< "Time = " << runTime.timeName() << endl;

        #include "createMesh.H" 

        #include "createFields.H" 

        Info << "min rho = " << min(rho.internalField()) << endl;
        Info << "max rho = " << max(rho.internalField()) << endl;

        Info << "min thermo rho = " << min(thermo.rho()().internalField()) << endl;
        Info << "max thermo rho = " << max(thermo.rho()().internalField()) << endl;

        Info << "total mass at Time " << runTime.timeName()  <<  " : " << fvc::domainIntegrate(rho).value() << endl;

        fileName path = runTime.caseName();

        labelList cylinderOutputAddressing(0);
        
        //-- Search for cylinderZoneID

        label cylinderZoneID = -1;
        word cylinderZoneName("none");
        
        if(mesh.cellZones().findZoneID("cylinderOutputCells") > -1)
        {
            cylinderZoneName = "cylinderOutputCells";
            cylinderZoneID = mesh.cellZones().findZoneID(cylinderZoneName);
        }

        if(cylinderZoneID < 0 && runTime.engineDict().found("cylinderSetName"))
        {
            cylinderZoneName = word(runTime.engineDict().lookup("cylinderSetName"));
            cylinderZoneID =  mesh.cellZones().findZoneID(cylinderZoneName);
        }
        
        
        //-- Check if fullMeshAfterIVC is active after IVC.
        //   If not, allocate cylinder cells to cylinderZoneID
        if
        (
            args.optionFound("fullMeshAfterIVC") 
            && 
            runTime.value() > (IVC-1e-3)
        )
        {
            cylinderOutputAddressing.setSize(rho.size(), -1);
            forAll(rho, celli)
            {
                cylinderOutputAddressing[celli] = celli;
            }
            
            Info << "--> Full mesh is considered as cylinder ouput cells because runTime value = " << runTime.value() << " [CAD] is greater or equal to IVC = " << IVC << " [CAD]" << endl;
        }
        else
        {
            if(args.optionFound("fullMeshAfterIVC"))
            {
                if(cylinderZoneID > -1)
                {
                    cylinderOutputAddressing = mesh.cellZones()[cylinderZoneID];
                    
                    Info << "--> Cylinder ouput cells are referred to '" << cylinderZoneName << "' cellZone, because runTime = " 
                            << runTime.value()  << " [CAD] is before IVC = " << IVC << " [CAD]" << endl;
                }
                else
                {
                    FatalErrorIn
                    (
                        "inCylFlowData.C"
                    )   << "    --> Cylinder ouput cells cellZone NOT FOUND!" << nl
                        << "        Please create it, specifying its name in the entry called 'cylinderSetName' of " << runTime.engineDict().name() << " dictionary" << nl 
                        << "        for ALL TIMES before IVC = " << IVC
                        << abort(FatalError);
                }
            }
            else
            {
                if(cylinderZoneID > -1)
                {
                    cylinderOutputAddressing = mesh.cellZones()[cylinderZoneID];
                    
                    Info << "--> Cylinder ouput cells are referred to '" << cylinderZoneName << "' cellZone" << endl;
                }
                else
                {
                    FatalErrorIn
                    (
                        "inCylFlowData.C"
                    )   << "    --> Cylinder ouput cells cellZone NOT FOUND!" << nl
                        << "        Please create it, specifying its name in the entry called 'cylinderSetName' of " << runTime.engineDict().name() << " dictionary"
                        << abort(FatalError);
                }
            }
        }            
                           
        Info << "Cylinder output cells found, size = " << cylinderOutputAddressing.size() << endl;
        Info << "Mesh size = " << rho.size() << endl;
          
        //* * * Do post-processing operations * * *//
               
        #include "computeChargeMotions.H"   

        #include "computeAverageValues.H"

        #include "computeInertia.H"

        #include "computeFlowPatches.H"

        if (!args.optionFound("noFuelAnalysis"))
        {
            #include "computeFuelAnalysis.H"
        }
        
        #include "writeFields.H" 

        Info << "\n###############################################################\n" << endl;
                
    }

    Info<< "End\n" << endl;

    return(0);
}


// ************************************************************************* //
