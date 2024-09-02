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
    
    scalar IVC = GREAT;
    if (args.optionReadIfPresent("fullMeshAfterIVC", IVC))
    {
        Info<< "The complete mesh will be considered as cylinder region after IVC = " << IVC << endl;
    }
    
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info << "\nStarting time loop\n" << endl;

    fileName path = runTime.caseName();
    OFstream chargeMotions(path+"/"+"chargeMotions.Cyl");
    OFstream chargeMotionsCorr(path+"/"+"chargeMotionsCorr.Cyl");
    OFstream inhomog(path+"/inhomog.Cyl");
    OFstream FlowCyl(path+"/massFlow.Cyl");
    OFstream avCyl(path+"/average.Cyl");
    
    chargeMotions << "Theta [cad]" << "\t" << "T.R. [-]" << "\t" << "S.R. [-]" << "\t" << "tke [m2/s2]" << "\t" << "crossT.R. [-]" << "\t" << "T.R. mass weighted [-]" << "\t" << "crossT.R. mass weighted [-]" << "\t" << "S.R.  mass weighted [-]" << endl;
    chargeMotionsCorr << "Theta [cad]" << "\t" << "T.R. [-]" << "\t" << "S.R. [-]" << "\t" << "tke [m2/s2]" << "\t" << "crossT.R. [-]" << "\t" << "T.R. mass weighted [-]" << "\t" << "crossT.R. mass weighted [-]" << "\t" << "S.R.  mass weighted [-]" << endl;
    inhomog << "Theta [cad]" << "\t" << "A/F" << "\t" << "lambda" << "\t" << "ih" << endl;
    avCyl << "Theta [cad]" << "\t" << "CylPressure" << "\t" << "CylTemperature" << "\t" << "CylTotMass" << "\t" << "EngineTotMass" << "\t" << "CylO2mass" << "\t" << "CylN2mass" << "\t" << "CylAirMass" << "\t" << "CylFuelMass" << "\t" << "CylAir+EGRMass" << "\t" << "CylEGRMass" << endl;   

    wordList flowPatches(0);
    flowPatches = wordList(engineControlDict.lookup("massFlowPatches"));
        
    forAll(flowPatches, i)
    {
        FlowCyl << "Theta [cad]" << "\t" << "massFlow" << "\t" << "p" << "\t" << "T" << "\t" << "U" << "\t" << "rho" << "\t" << "patchName:" << flowPatches[i] << "\t" ;
    }
    
    FlowCyl << endl;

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

        volScalarField afRatio = ((1.0 - externalEGR)*composition.Y("O2")*(1.0 +
        .766/.233))/(composition.Y(fuelName)+SMALL);

        scalar afStoich =
        (n + m/2.0) * (O2.W() + 3.7619 *
        N2.W()) / fuel.W();

        volScalarField lambda
        (
            IOobject
            (
                "lambda",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            (afRatio)/afStoich
        );

        volScalarField phiEq
        (
            IOobject
            (
                "phiEq",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            1.0/(lambda+SMALL)
        );

        lambda.write();     //-Check if move to "writeFields.H" header to control if write or not
        phiEq.write();      //-Check if move to "writeFields.H" header to control if write or not
    
        scalarField lambdaMass(lambdaValues.size(), 0.0);

        fileName path = runTime.caseName();
        OFstream lambdaData(path+"/"+runTime.timeName()+"/lambdaMass");
        
        //- Create an OFstream for each fieldI to analyze
        Info << "Size of fieldsToProcess = " << fieldsToProcess.size() << endl;
        List<OFstream*> fieldsToProcessVolume(fieldsToProcess.size());
        
        forAll(fieldsToProcess, fieldI)
        {
            //- Occupation of cylinder volume by fieldI sub-intervals
	        fieldsToProcessVolume[fieldI] = new OFstream(path+"/"+runTime.timeName()+"/"+fieldsToProcess[fieldI]+"VolExtInCyl");
        }
        
  
        
        //* * * Create labelList for cylinder cells * * *//
        labelList cylinderOutputAddressing(0);
        
        
        //-- Search for cylinderZoneID
        label cylinderZoneID = -1;
        word cylinderZoneName("none");
        
        if(mesh.cellZones().findZoneID("cylinderOutputCells") > -1)
        {
            cylinderZoneName = "cylinderOutputCells";
            cylinderZoneID = mesh.cellZones().findZoneID(cylinderZoneName);
        }

        if(cylinderZoneID < 0)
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
        
        //- 1st part
        //if(cylinderZoneID > -1)
        {

            scalar fuelTot = 0.0;
            scalar volTot = 0.0;
            
                      
           
            forAll(cylinderOutputAddressing, j)
            {
                label celli = cylinderOutputAddressing[j];
                fuelTot += composition.Y(fuelName)[celli]*rho[celli]*mesh.V()[celli];
                volTot += mesh.V()[celli];

                forAll(lambdaMass, i)
                {
                    if(i == 0)
                    {
                        if
                        (
                            (
                                lambda[celli]
                                <
                                (
                                    lambdaValues[0] + 0.5 *
                                    (
                                        lambdaValues[1]
                                        - lambdaValues[0]
                                    )
                                )
                            )
                        )
                        {
                            lambdaMass[i] += composition.Y(fuelName)[celli] * rho[celli] * mesh.V()[celli];
                        }
                    }
                    else if(i > 0 && i < lambdaValues.size() - 1)
                    {
                        if
                        (
                            (
                                lambda[celli]
                                >=
                                (
                                    lambdaValues[i]
                                    -
                                    0.5
                                    *
                                    (
                                        lambdaValues[i]
                                        - lambdaValues[i-1]
                                    )
                                )
                            )
                            &&
                            (
                                lambda[celli]
                                <
                                (
                                    lambdaValues[i]
                                    +
                                    0.5
                                    *
                                    (
                                        lambdaValues[i+1]
                                        - lambdaValues[i]
                                    )
                                )
                            )
                        )
                        {
                            lambdaMass[i] += composition.Y(fuelName)[celli] * rho[celli] * mesh.V()[celli];
                        }

                    }
                    else
                    {
                        if
                        (
                            (
                                lambda[celli]
                                >=
                                (
                                    lambdaValues[i]
                                    -
                                    0.5
                                    *
                                    (
                                        lambdaValues[i]
                                        - lambdaValues[i-1]
                                    )
                                )
                            )
                        )
                        {
                            lambdaMass[i] += composition.Y(fuelName)[celli] * rho[celli] * mesh.V()[celli];
                        }

                    }
                }
                
                
                //- Calculations on each fieldI to analyze
                forAll(fieldsToProcess, fieldI)
                {

                    bool foundFieldInInterval = false;
                
                    forAll(fieldsToProcessIntervals[fieldI], intervalI)
                    {   

                        
                        if
                        (
                            (
                                fieldsToProcessOutput[fieldI]()[celli]
                                >
                                (fieldsToProcessIntervals[fieldI][intervalI].first()-VSMALL)    //CHECK if OK!
                            )
                            &&
                            (
                                fieldsToProcessOutput[fieldI]()[celli]
                                <
                                fieldsToProcessIntervals[fieldI][intervalI].second()            //CHECK if OK!
                            )
                        )
                        {
                            fieldsProcessed[fieldI][intervalI] += mesh.V()[celli];
                            foundFieldInInterval = true;
                        }
                    
                    }
                    
                    /*
                    if(!foundFieldInInterval)
                    {
                        Info << "not found in interval, val = " << fieldsToProcessOutput[fieldI]()[celli] << endl;
                    } 
                    */
                                       
                                        
                }
            }

            lambdaMass /= (fuelTot+SMALL);
            
            //- Perform additional options to fieldI calculations
            forAll(fieldsToProcess, fieldI)
            {
                if(normalizeVolField[fieldI])
                {
                    fieldsProcessed[fieldI] /= (volTot+SMALL);
                }
            }

            Info << "total fuel = " << fuelTot << endl;
            Info << "total Vol = " << volTot << endl;

            forAll(lambdaMass, i)
            {
                lambdaData <<  lambdaValues[i] << "\t" << lambdaMass[i]  << endl;
            }
            
            
            //- Write on OFstream of each fieldI to analyze
            forAll(fieldsToProcess, fieldI)
            {
                
                forAll(fieldsToProcessIntervals[fieldI], intervalI)
                {
                    //- Occupation of cylinder volume by fieldI sub-intervals
                    *fieldsToProcessVolume[fieldI] << intervalI+1 << "\t"                                               //- Interval number
                                                    << fieldsToProcessIntervals[fieldI][intervalI].first() << "\t"      //- Lower bound of specified interval
                                                    << fieldsToProcessIntervals[fieldI][intervalI].second() << "\t"     //- Upper bound of specified interval
                                                    << fieldsProcessed[fieldI][intervalI]  << endl;                     //- Occupation of cylinder volume by fieldI
                }
            }

             
        }
        
        
        //- 2nd part
        //if(cylinderZoneID > -1)
        {

            chargeMotions << runTime.timeName() << "\t";
            chargeMotionsCorr << runTime.timeName() << "\t";
 
            label linerIndex = mesh.boundaryMesh().findPatchID(linerName);

            scalar minZLiner = min(mesh.boundary()[linerIndex].patch().localPoints()).z();
            scalar maxZLiner = max(mesh.boundary()[linerIndex].patch().localPoints()).z();

            scalar meanZLiner = 0.5 * (minZLiner + maxZLiner);

            vector tumbleCentre(userTumbleCentre.x(), userTumbleCentre.y(), meanZLiner);

            Info << "tumbleCentre = " << tumbleCentre << endl;

            vector swirlCentre(userSwirlCentre.x(), userSwirlCentre.y(), meanZLiner);
            
            Info << "swirlCentre = " << swirlCentre << endl;

            plane tumblePlane
            (
                tumbleCentre,
                tumbleAxis
            );
            
            plane crossTumblePlane
            (
                tumbleCentre,
                crossTumbleAxis
            );

            plane swirlPlane
            (
                tumbleCentre,
                swirlAxis
            );

            boolList tumbleCells(cylinderOutputAddressing.size(), false);
            boolList crossTumbleCells(cylinderOutputAddressing.size(), false);
            boolList swirlCells(cylinderOutputAddressing.size(), false);

            label nTumbleCells = 0;
            label nCrossTumbleCells = 0;
            label nSwirlCells = 0;

            forAll(tumbleCells, i)
            {
                vector centre = mesh.C()[cylinderOutputAddressing[i]];

                scalar tumbleDistance(tumblePlane.distance(centre));
                scalar crossTumbleDistance(crossTumblePlane.distance(centre));
                scalar swirlDistance(swirlPlane.distance(centre));

                if(tumbleDistance < tumbleTol)
                {
                    tumbleCells[i] = true;
                    nTumbleCells++;
                }
                
                if(crossTumbleDistance < crossTumbleTol)
                {
                    crossTumbleCells[i] = true;
                    nCrossTumbleCells++;
                }

                if(swirlDistance < swirlTol)
                {
                    swirlCells[i] = true;
                    nSwirlCells++;
                }

            }

            Info << "Tumble cells = " << nTumbleCells << endl;
            Info << "Cross tumble cells = " << nCrossTumbleCells << endl;
            Info << "Swirl cells = " << nSwirlCells << endl;
            Info << "Output cells = " << tumbleCells.size() << endl;

            scalar denTumble = 0.0;
            vector numTumble = vector::zero;
            scalar denCrossTumble = 0.0;
            vector numCrossTumble = vector::zero;
            scalar denSwirl = 0.0;
            vector numSwirl = vector::zero;
            
            scalar denTumbleMassWeighted = 0.0;
            vector numTumbleMassWeighted = vector::zero;
            scalar denCrossTumbleMassWeighted = 0.0;
            vector numCrossTumbleMassWeighted = vector::zero;
            scalar denSwirlMassWeighted = 0.0;
            vector numSwirlMassWeighted = vector::zero;
            
            scalar engineRadPerSec = ((2.0 * constant::mathematical::pi * rpmValue / 60.0)).value();
            
            Info << "Engine speed = " << engineRadPerSec << " [rad/s]" << endl;
            
            // New variables needed for new tumble, crossTumble and swirl calculations -->
            
            scalar denTumbleCorr = 0.0;
            vector numTumbleCorr = vector::zero;
            scalar denCrossTumbleCorr = 0.0;
            vector numCrossTumbleCorr = vector::zero;
            scalar denSwirlCorr = 0.0;
            vector numSwirlCorr = vector::zero;
            
            scalar denTumbleCorrMassWeighted = 0.0;
            vector numTumbleCorrMassWeighted = vector::zero;
            scalar denCrossTumbleCorrMassWeighted = 0.0;
            vector numCrossTumbleCorrMassWeighted = vector::zero;
            scalar denSwirlCorrMassWeighted = 0.0;
            vector numSwirlCorrMassWeighted = vector::zero;
            
            // <---

            forAll(tumbleCells, i)
            {
                if(tumbleCells[i])
                {
                    const label& celli = cylinderOutputAddressing[i];
                    vector r = mesh.C()[celli] - tumbleCentre;

                    // Original calculation (with 3D distance) --> correct ONLY if tumbleTol is LOW.
                    // Because denominator is not the distance from tumble axis but from a point (tumble center)
                    
                    //  r -= r.y()*vector(0, 1, 0);

                    numTumble += r ^ U[celli];
                    denTumble += r & r;
                    
                    numTumbleMassWeighted += rho[celli] * mesh.V()[celli] * r ^ U[celli];
                    denTumbleMassWeighted += rho[celli] * mesh.V()[celli] * r & r;
                    
                    
                    
                    // New calculation, with distance from tumble axis
                    // calculated on tumble plane (valid also if the contribution of
                    // the whole 3D field is considered - namely tumbleTol HIGH)
                    
                    // -- New tumble calculations
                    vector rOutTumblePlane = tumbleAxis*(r & tumbleAxis);                    
                                       
                    vector rTumble = r - rOutTumblePlane;                    
                    
                    numTumbleCorr += mesh.V()[celli] * rTumble ^ U[celli];
                    denTumbleCorr += mesh.V()[celli] * rTumble & rTumble;
                    
                    numTumbleCorrMassWeighted += rho[celli] * mesh.V()[celli] * rTumble ^ U[celli];
                    denTumbleCorrMassWeighted += rho[celli] * mesh.V()[celli] * rTumble & rTumble;
                }
            }

          
            Info << "Tumble is = " << numTumble / (denTumble+SMALL) / engineRadPerSec << endl;
            Info << "Tumble corrected is = " << numTumbleCorr / (denTumbleCorr+SMALL) / engineRadPerSec << endl;


            chargeMotions <<  ((numTumble / (denTumble+SMALL) / engineRadPerSec) & (tumbleAxis)) << "\t";
            chargeMotionsCorr <<  ((numTumbleCorr / (denTumbleCorr+SMALL) / engineRadPerSec) & (tumbleAxis)) << "\t";
            
            
            forAll(crossTumbleCells, i)
            {
                if(crossTumbleCells[i])
                {
                    const label& celli = cylinderOutputAddressing[i];
                    vector r = mesh.C()[celli] - tumbleCentre;

                    // Original calculation (with 3D distance) --> correct ONLY if crossTumbleTol is LOW.
                    // Because denominator is not the distance from cross tumble axis but from a point (tumble center)
                    
                    //  r -= r.y()*vector(0, 1, 0);

                    numCrossTumble += r ^ U[celli];
                    denCrossTumble += r & r;
                    
                    numCrossTumbleMassWeighted += rho[celli] * mesh.V()[celli] * r ^ U[celli];
                    denCrossTumbleMassWeighted += rho[celli] * mesh.V()[celli] * r & r;
                    
                    
                    
                    // New calculation, with distance from cross-tumble axis
                    // calculated on cross-tumble planes (valid also if the contribution of
                    // the whole 3D field is considered - namely crossTumbleTol HIGH)
                    
                    // -- New cross tumble calculations
                    vector rOutCrossTumblePlane = crossTumbleAxis*(r & crossTumbleAxis);
                    
                    vector rCrossTumble = r - rOutCrossTumblePlane;                    
                    
                    numCrossTumbleCorr += mesh.V()[celli] * rCrossTumble ^ U[celli];
                    denCrossTumbleCorr += mesh.V()[celli] * rCrossTumble & rCrossTumble;
                    
                    numCrossTumbleCorrMassWeighted += rho[celli] * mesh.V()[celli] * rCrossTumble ^ U[celli];
                    denCrossTumbleCorrMassWeighted += rho[celli] * mesh.V()[celli] * rCrossTumble & rCrossTumble;
                }
            }

          
            //- Cross Tumble written afterwards, to avoid changing previous post-processing routines!!


            forAll(swirlCells, i)
            {
                if(swirlCells[i])
                {
                    const label& celli = cylinderOutputAddressing[i];
                    vector r = mesh.C()[celli] - swirlCentre;

                    // Original calculation (with 3D distance) --> correct ONLY if swirlTol is LOW.
                    // Because denominator is not the distance from tumble axis but from a point (tumble center)
                    
                    // r -= r.z()*vector(0, 0, 1);

                    numSwirl += r ^ U[celli];
                    denSwirl += r & r;
                    
                    numSwirlMassWeighted += rho[celli] * mesh.V()[celli] * r ^ U[celli];
                    denSwirlMassWeighted += rho[celli] * mesh.V()[celli] * r & r;
                    
                    
                    
                    // New calculation, with distance from swirl axis
                    // calculated on swirl plane (valid also if the contribution of
                    // the whole 3D field is considered - namely swirlTol HIGH)
                    
                    // -- New swirl calculations
                    vector rOutSwirlPlane = swirlAxis*(r & swirlAxis);                    
                                       
                    vector rSwirl = r - rOutSwirlPlane;                    
                    
                    numSwirlCorr += mesh.V()[celli] * rSwirl ^ U[celli];
                    denSwirlCorr += mesh.V()[celli] * rSwirl & rSwirl;
                    
                    numSwirlCorrMassWeighted += rho[celli] * mesh.V()[celli] * rSwirl ^ U[celli];
                    denSwirlCorrMassWeighted += rho[celli] * mesh.V()[celli] * rSwirl & rSwirl;
                }
            }

            Info << "Swirl is = " << numSwirl / (denSwirl+SMALL) / engineRadPerSec << endl;
            Info << "Swirl corrected is = " << numSwirlCorr / (denSwirlCorr+SMALL) / engineRadPerSec << endl;


            chargeMotions <<  ((numSwirl / (denSwirl+SMALL) / engineRadPerSec) & (swirlAxis)) << "\t";
            chargeMotionsCorr <<  ((numSwirlCorr / (denSwirlCorr+SMALL) / engineRadPerSec) & (swirlAxis)) << "\t";


            volScalarField k
            (
                IOobject
                (
                    "k",
                    runTime.timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                ),
                mesh
            );


            // average tke

            scalar totCylMass = 0.0;
            scalar meank = 0.0;

            forAll(tumbleCells, i)
            {
                const label& celli = cylinderOutputAddressing[i];
                totCylMass += mesh.V()[celli] * rho[celli];
                meank += k[celli] * mesh.V()[celli] * rho[celli];
            }
            
            meank /= totCylMass;

            chargeMotions << meank << "\t";
            chargeMotionsCorr << meank << "\t";
            
            
            //- Cross Tumble
            
            Info << "Cross tumble is = " << numCrossTumble / (denCrossTumble+SMALL) / engineRadPerSec << endl;
            Info << "Cross tumble corrected is = " << numCrossTumbleCorr / (denCrossTumbleCorr+SMALL) / engineRadPerSec << endl;

            chargeMotions <<  ((numCrossTumble / (denCrossTumble+SMALL) / engineRadPerSec) & (crossTumbleAxis)) << "\t";
            chargeMotionsCorr <<  ((numCrossTumbleCorr / (denCrossTumbleCorr+SMALL) / engineRadPerSec) & (crossTumbleAxis)) << "\t";
            
            
            //- Tumble, Cross Tumble and Swirl mass weighted
            
            Info << "Mass weighted Tumble is = " << numTumbleMassWeighted / (denTumbleMassWeighted+SMALL) / engineRadPerSec << endl;
            Info << "Mass weighted Cross Tumble is = " << numCrossTumbleMassWeighted / (denCrossTumbleMassWeighted+SMALL) / engineRadPerSec << endl;
            Info << "Mass weighted Swirl is = " << numSwirlMassWeighted / (denSwirlMassWeighted+SMALL) / engineRadPerSec << endl;

            chargeMotions <<  ((numTumbleMassWeighted / (denTumbleMassWeighted+SMALL) / engineRadPerSec) & (tumbleAxis)) << "\t";
            chargeMotions <<  ((numCrossTumbleMassWeighted / (denCrossTumbleMassWeighted+SMALL) / engineRadPerSec) & (crossTumbleAxis)) << "\t";
            chargeMotions <<  ((numSwirlMassWeighted / (denSwirlMassWeighted+SMALL) / engineRadPerSec) & (swirlAxis)) << endl;
            
            Info << "Mass weighted Tumble corrected is = " << numTumbleCorrMassWeighted / (denTumbleCorrMassWeighted+SMALL) / engineRadPerSec << endl;
            Info << "Mass weighted Cross Tumble corrected is = " << numCrossTumbleCorrMassWeighted / (denCrossTumbleCorrMassWeighted+SMALL) / engineRadPerSec << endl;
            Info << "Mass weighted Swirl corrected is = " << numSwirlCorrMassWeighted / (denSwirlCorrMassWeighted+SMALL) / engineRadPerSec << endl;
            
            chargeMotionsCorr <<  ((numTumbleCorrMassWeighted / (denTumbleCorrMassWeighted+SMALL) / engineRadPerSec) & (tumbleAxis)) << "\t";
            chargeMotionsCorr <<  ((numCrossTumbleCorrMassWeighted / (denCrossTumbleCorrMassWeighted+SMALL) / engineRadPerSec) & (crossTumbleAxis)) << "\t";
            chargeMotionsCorr <<  ((numSwirlCorrMassWeighted / (denSwirlCorrMassWeighted+SMALL) / engineRadPerSec) & (swirlAxis)) << endl;
            

            // get inhomogeneity

            scalar totFuelMass = 0.0;
            scalar totAirMass = 0.0;

            forAll(tumbleCells, i)
            {
                const label& celli = cylinderOutputAddressing[i];
                totFuelMass += rho[celli] * mesh.V()[celli] * composition.Y(fuelName)[celli];
                totAirMass += rho[celli] * mesh.V()[celli] * (1.0 - externalEGR) * composition.Y("O2")[celli] * (1.0 + .766/.233);
            }
            scalar meanYFuel = totFuelMass / totCylMass;
            scalar avgAfRatio = totAirMass / (totFuelMass + SMALL);
            
            Info << "computed fuel mass = " << totFuelMass << endl;
            Info << "computed air mass = " << totAirMass << endl;
            Info << "computed AF ratio = " << avgAfRatio << endl;

            scalar YfuelVar = 0.0;

            forAll(tumbleCells, i)
            {
                const label& celli = cylinderOutputAddressing[i];
                YfuelVar += ::sqr(meanYFuel - composition.Y(fuelName)[celli]);
            }

            scalar sigmaih = ::sqrt(avgAfRatio)/ (1.0 + avgAfRatio);
            scalar sigma = ::sqrt(YfuelVar/tumbleCells.size());

            Info << "computed sigma = " << sigma << endl;
            Info << "computed sigmaih = " << sigmaih << endl;

            Info << "computed cyl. mass = " <<totCylMass << endl;

            scalar ih = 1.0 - sigma/(sigmaih+SMALL);

            inhomog << runTime.timeName() << "\t"
                << avgAfRatio << "\t"
                << avgAfRatio/afStoich << "\t"
                << ih << endl;

        }

        forAll(flowPatches, i)
        {
                      
            if(mesh.boundaryMesh().findPatchID(flowPatches[i]) > 0)
            {
                label patchID = mesh.boundaryMesh().findPatchID(flowPatches[i]);
                scalar flow = 0.0;
                scalar p_ = 0.0;
                scalar T_ = 0.0;
                scalar A_ = 0.0;
                scalar rho_ = 0.0;
                scalar U_ = 0.0;

                forAll(U.boundaryField()[patchID], facei)
                {
                    flow += mesh.boundary()[patchID].Sf()[facei] & U.boundaryField()[patchID][facei]
                    *
                    rho.boundaryField()[patchID][facei];

                    U_ += mesh.boundary()[patchID].Sf()[facei] & U.boundaryField()[patchID][facei];
                    p_ += mesh.boundary()[patchID].magSf()[facei] * p.boundaryField()[patchID][facei];
                    T_ += mesh.boundary()[patchID].magSf()[facei] *  T.boundaryField()[patchID][facei];
                    A_ += mesh.boundary()[patchID].magSf()[facei];
                    rho_ += mesh.boundary()[patchID].magSf()[facei] * rho.boundaryField()[patchID][facei];
                }

                p_ /= A_;
                T_ /= A_;
                U_ /= A_;
                rho_ /= A_;

                FlowCyl << runTime.timeName() << "\t" << flow << "\t"<< p_ << "\t" << T_ << "\t" << U_ << "\t" << rho_ << "\t" << "\t" ;

            }


        }
        
        FlowCyl << endl;

        scalarField isCylinderCell(rho.size(), 0);
        
        
        //- 3rd part
        //if(cylinderZoneID > -1)
        {

            scalar p_ = 0.0;
            scalar T_ = 0.0;
            scalar V_ = 0.0;
            scalar rho_ = 0.0;
            scalar mass_ = 0.0;
            scalar O2mass_ = 0.0;
            scalar N2mass_ = 0.0;
            scalar Airmass_ = 0.0;
            scalar fuel_mass_ = 0.0;
            scalar air_egr_mass_ = 0.0;
            scalar egr_mass_ = 0.0;

            forAll(cylinderOutputAddressing, j)
            {
                label celli = cylinderOutputAddressing[j];
                p_ += p[celli]*mesh.V()[celli];
                V_ += mesh.V()[celli];
                T_ += T[celli]*mesh.V()[celli];
                mass_ += rho[celli]*mesh.V()[celli];
                O2mass_ += rho[celli]*mesh.V()[celli]* composition.Y("O2")[celli];
                N2mass_ += rho[celli]*mesh.V()[celli]* composition.Y("N2")[celli];
                Airmass_ += rho[celli]*mesh.V()[celli]* composition.Y("O2")[celli] * (1.0 + .766/.233);
                fuel_mass_ += rho[celli]*mesh.V()[celli]* composition.Y(fuelName)[celli];
                air_egr_mass_ += rho[celli]*mesh.V()[celli] - rho[celli]*mesh.V()[celli]* composition.Y(fuelName)[celli];
                egr_mass_ += rho[celli]*mesh.V()[celli] - rho[celli]*mesh.V()[celli]* composition.Y(fuelName)[celli] - rho[celli]*mesh.V()[celli]* composition.Y("O2")[celli] * (1.0 + .766/.233);
            }

            p_ /= V_;
            T_ /= V_;

            Info << "cylinder pressure = " << p_ << endl;
            Info << "cylinder temperature = " << T_ << endl;
            Info << "cylinder mass = " << mass_ << endl;
            Info << "total engine mass = " << fvc::domainIntegrate(rho).value() << endl;
            Info << "cylinder O2 mass = " << O2mass_ << endl;
            Info << "cylinder N2 mass = " << N2mass_ << endl;
            Info << "cylinder air mass = " << Airmass_ << endl;
            Info << "cylinder fuel mass = " << fuel_mass_ << endl;
            Info << "cylinder air + EGR mass = " << air_egr_mass_ << endl;
            Info << "cylinder EGR mass = " << egr_mass_ << endl;

            avCyl << runTime.timeName() 
                    << "\t" << p_ // 2
                    << "\t" << T_ // 3
                    << "\t" << mass_ // 4
                    << "\t" << fvc::domainIntegrate(rho).value() // 5
                    << "\t" << O2mass_  // 6
                    << "\t" << N2mass_  // 7
                    << "\t" << Airmass_ // 8
                    << "\t" << fuel_mass_ // 9
                    << "\t" << air_egr_mass_ // 10 
                    << "\t" << egr_mass_ << endl; // 11

            
            forAll(thermo.composition().Y(), ns)
            {
                
                Info << "Y " << thermo.composition().Y()[ns].name() << ", mass = " << fvc::domainIntegrate(rho*thermo.composition().Y()[ns]).value() << endl;
                
            }
           

        }
        
        #include "writeFields.H" 
                
    }

    Info<< "End\n" << endl;

    return(0);
}


// ************************************************************************* //
