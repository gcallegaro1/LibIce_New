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
    premixedCombustionData

Description
    Utility for processing useful data of premixed combustion cases.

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

#include "multiCycleEngineTime.H"   //- Check if needed

#include "fixedTotalEnthalpyFvPatchScalarField.H"
#include "gradientTotalEnthalpyFvPatchScalarField.H"
#include "mixedTotalEnthalpyFvPatchScalarField.H"

#include "fixedTotalUnburntEnthalpyFvPatchScalarField.H"
#include "gradientTotalUnburntEnthalpyFvPatchScalarField.H"
#include "mixedTotalUnburntEnthalpyFvPatchScalarField.H"

#include "momentumTransportModel.H"
#include "fluidThermophysicalTransportModel.H"

typedef gasHThermoPhysics gasMixtureProperties;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #define _isEngineSolver
    
    argList::validOptions.insert("startTime", "field name"); 
    
    argList::addOption
    (
        "fuelMixtureFractions", 
        "list",
        "specify a list of all mixture fractions characterizeing the multi-component fuel. Eg: '(Z)' if single-fuel; '(Zfuel1 Zfuel2)' if dual-fuel"
    );
    
    argList::addOption
    (
        "fuelMixtureFractionsSpeciesName", 
        "list",
        "specify a list of species names for each mixture fraction specified in 'fuelMixtureFractions' option. Eg: '(CH4)' if single-fuel; '(NH3 H2)' if dual-fuel"
    );
    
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
    
    argList::addOption
    (
        "bLimForCombustionRegimes", 
        "b",
        "lower limit of regress variable value for combustion regimes calculations. Default 0 (also burned mixture considered)."
    );

    #   include "addTimeOptions.H"
    #   include "setRootCase.H" 
    #   include "createEngineTime.H" 

    #   include "createFullCyclesTime.H" 

    instantList Times = timeSelector::select0(runTime, args);

    #   include "checkTimeOptions.H"


    //- Read the fuel mixture fractions
    wordList ZFuelNames;
    if (args.optionFound("fuelMixtureFractions"))
    {
        ZFuelNames = readList<word>(args.optionLookup("fuelMixtureFractions")());
        Info << "The fuel mixture fractions are represented by the following fields: " << ZFuelNames << endl;
    }
    else
    {
        FatalErrorIn
        (
            "premixedCombustionData.C"
        )   << "    --> At least 1 mixture fraction field must be specified with 'fuelMixtureFractions' option!" << nl
            << "        Please read the utility description with '- help' option."
            << abort(FatalError);
    }
    
    //- Read the fuel mixture fractions names
    wordList ZFuelSpeciesNames;
    if (args.optionFound("fuelMixtureFractionsSpeciesName"))
    {
        ZFuelSpeciesNames = readList<word>(args.optionLookup("fuelMixtureFractionsSpeciesName")());
        label ZFuelNamesSize = ZFuelNames.size();
        label ZFuelSpeciesNamesSize = ZFuelSpeciesNames.size();
        
        if(ZFuelSpeciesNamesSize != ZFuelNamesSize)
        {
            FatalErrorIn
            (
                "premixedCombustionData.C"
            )   << "    --> The list of 'fuelMixtureFractionsSpeciesName' must be of the same length of 'fuelMixtureFractions' list!" << nl
                << "        Please read the utility description with '- help' option."
                << abort(FatalError);
        }
        
        Info << "The fuel mixture fractions species name are: " << ZFuelSpeciesNames << endl;
    }
    else
    {
        FatalErrorIn
        (
            "premixedCombustionData.C"
        )   << "    --> The list of 'fuelMixtureFractionsSpeciesName' must be specified consistently with 'fuelMixtureFractions' list!" << nl
            << "        Please read the utility description with '- help' option."
            << abort(FatalError);
    }
    
    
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
    
    scalar bMinForCombReg = 0.0;
    if (args.optionReadIfPresent("bLimForCombustionRegimes", bMinForCombReg))
    {
        Info<< "The combustion regimes will be calculated only inside cells with b >= " << bMinForCombReg << endl;
    }
    else
    {
        Info<< "The combustion regimes will be calculated in all cells" << endl;
    }
    
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info << "\nStarting time loop\n" << endl;

    fileName path = runTime.caseName();
    
    
    //- Create global output files
    
    #include "createAverageOutput.H"
 

      
      
    //- Calculate RPM value if crankConRod    

    dimensionedScalar rpmValue("great", dimless/dimTime, GREAT);

    if(isA<crankConRod>(runTime))
    {
    
        crankConRod& cCR = static_cast<crankConRod&>(runTimePtr());
        rpmValue = cCR.rpm();
        
    }
    

    forAll(Times, timeI)
    {
    
        runTime.setTime(Times[timeI], timeI);

        Info << "Time = " << runTime.timeName() << endl;

        #include "createMesh.H" 

        #include "createFields.H" 
        
        #include "createTracers.H"
        
        #include "readGasProperties.H"

        #include "createhhu.H" 
        
        #include "createDerivedFields.H" 


        //- Create output files for specific time
        #include "createCombustionRegimesOutput.H" 


        //* * * * * * * * * * * * * * * * * * * * * * * * *// <----- TO CHECK
        //* * * Create labelLists for 
        //      -) Cylinder cells (classical engine or "pre-chamber + main-chamber") - Closed valves domain
        //      -) Pre-chamber cells
        //      -) Main-chamber cells
        
         #include "findZonesNames.H"
         
        DynamicList<label> preChamberCells;     //- Pre-chamber cells
        DynamicList<label> chamberCells;        //- Main-chamber cells
        DynamicList<label> cylCells;            //- Cylinder cells (pre-chamber + main-chamber)
        boolList isPrechamber(0);
        boolList isCyl(0);

        #include "createLabelLists.H"
        
        
        labelList cylinderOutputAddressing(0);
        
        /* // <----- TO CHECK!!! <<<<<<<<<
        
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
                        "premixedCombustionData.C"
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
                        "premixedCombustionData.C"
                    )   << "    --> Cylinder ouput cells cellZone NOT FOUND!" << nl
                        << "        Please create it, specifying its name in the entry called 'cylinderSetName' of " << runTime.engineDict().name() << " dictionary"
                        << abort(FatalError);
                }
            }
        }            
                           
        Info << "Cylinder output cells found, size = " << cylinderOutputAddressing.size() << endl;
        Info << "Mesh size = " << rho.size() << endl;
        
        */ // <----- TO CHECK!!! <<<<<<<<<

        
        //* * * Do post-processing operations * * *//
        
        //- Global data over the mixture inside pre-chamber
        {
            scalar totEngineMass_ = fvc::domainIntegrate(rho).value();   //- Total engine mass
            
            scalar P_ = 0.0;        //- Pressure
            scalar V_ = 0.0;        //- Volume
            scalar mass_ = 0.0;     //- Mass
            scalar Vu_ = 0.0;       //- Unburned volume
            scalar Vb_ = 0.0;       //- Burned volume
            scalar VBal_ = 0.0;     //- Volume balance
            scalar massBal_ = 0.0;  //- Mass balance
            
            //- Inside unburned volume Vu_
            scalar Tu_ = 0.0;           //- Unburned mixture temperature
            scalar Pu_ = 0.0;           //- Unburned mixture pressure
            scalar massU_ = 0.0;        //- Unburned mass
            scalar fracVu_ = 0.0;       //- Unburned volume fraction
            scalar fracMassU_ = 0.0;    //- Unburned mass fraction
            
            //- Inside burned volume Vb_
            scalar Tb_ = 0.0;           //- Burned mixture temperature
            scalar Pb_ = 0.0;           //- Burned mixture pressure
            scalar massB_ = 0.0;        //- Burned mass
            scalar fracVb_ = 0.0;       //- Burned volume fraction
            scalar fracMassB_ = 0.0;    //- Burned mass fraction

            //- Iterate over all pre-chamber cells
            forAll(preChamberCells, j)
            {
                label celli = preChamberCells[j];
                
                P_ += p[celli]*mesh.V()[celli];
                V_ += mesh.V()[celli];
                mass_ += rho[celli]*mesh.V()[celli];
                Vu_ += b[celli]*mesh.V()[celli];            //- evaulate if limit b between 0 and 1!
                Vb_ += (1.0 - b[celli])*mesh.V()[celli];
                
                Tu_ += T[celli]*b[celli]*rho[celli]*mesh.V()[celli];
                Pu_ += p[celli]*b[celli]*mesh.V()[celli];
                massU_ += b[celli]*rho[celli]*mesh.V()[celli];
                
                Tb_ += T[celli]*(1.0 - b[celli])*rho[celli]*mesh.V()[celli];
                Pb_ += p[celli]*(1.0 - b[celli])*mesh.V()[celli];
                massB_ += (1.0 - b[celli])*rho[celli]*mesh.V()[celli];
            }
            
            reduce(P_, sumOp<scalar>());
            reduce(V_, sumOp<scalar>());
            reduce(mass_, sumOp<scalar>());
            reduce(Vu_, sumOp<scalar>());
            reduce(Vb_, sumOp<scalar>());
            
            reduce(Tu_, sumOp<scalar>());
            reduce(Pu_, sumOp<scalar>());
            reduce(massU_, sumOp<scalar>());
            
            reduce(Tb_, sumOp<scalar>());
            reduce(Pb_, sumOp<scalar>());
            reduce(massB_, sumOp<scalar>());

            P_ /= V_;
            Tu_ /= massU_;
            Pu_ /= Vu_;
            Tb_ /= massB_;
            Pb_ /= Vb_;
            
            VBal_ = ((Vu_ + Vb_ - V_) / V_ ) * 100;                 //- Volume balance [%]
            massBal_ = ((massU_ + massB_ - mass_) / mass_ ) * 100;  //- Mass balance [%]
            
            fracVu_ = Vu_ / V_;
            fracMassU_ = massU_ / mass_;
            
            fracVb_ = Vb_ / V_;
            fracMassB_ = massB_ / mass_;

            Info << "prechamber pressure [bar] = " << P_/1e5 << endl;
            Info << "prechamber volume [cm3] = " << V_*1e6 << endl;
            Info << "prechamber mass [mg] = " << mass_*1e6 << endl;
            Info << "total engine mass [mg] = " << totEngineMass_*1e6 << endl;
            Info << "prechamber volume balance [%] = " << VBal_ << endl;
            Info << "prechamber mass balance [%] = " << massBal_ << endl;
            
            Info << "prechamber unburned volume [cm3] = " << Vu_*1e6 << endl;
            Info << "prechamber unburned temperature [K] = " << Tu_ << endl;
            Info << "prechamber unburned pressure [bar] = " << Pu_/1e5 << endl;
            Info << "prechamber unburned mass [mg] = " << massU_*1e6 << endl;
            Info << "prechamber unburned volume fraction [-] = " << fracVu_ << endl;
            Info << "prechamber unburned mass fraction [-] = " << fracMassU_ << endl;
            
            Info << "prechamber burned volume [cm3] = " << Vb_*1e6 << endl;
            Info << "prechamber burned temperature [K] = " << Tb_ << endl;
            Info << "prechamber burned pressure [bar] = " << Pb_/1e5 << endl;
            Info << "prechamber burned mass [mg] = " << massB_*1e6 << endl;
            Info << "prechamber burned volume fraction [-] = " << fracVb_ << endl;
            Info << "prechamber burned mass fraction [-] = " << fracMassB_ << endl;

            
            globalMixAvValsPC       << runTime.timeName()
                                    << "\t" << P_                       // 2 - Pressure 
                                    << "\t" << V_                       // 3 - Volume 
                                    << "\t" << mass_                    // 4 - Mass
                                    << "\t" << totEngineMass_           // 5 - Total engine mass
                                    << "\t" << VBal_                    // 6 - Volume balance 
                                    << "\t" << massBal_                 // 7 - Mass balance 
                                    << endl;
                        
            unnburnedMixAvValsPC    << runTime.timeName()
                                    << "\t" << Pu_                      // 2 - Unburned mixture pressure 
                                    << "\t" << Vu_                      // 3 - Unburned volume 
                                    << "\t" << massU_                   // 4 - Unburned mass 
                                    << "\t" << Tu_                      // 5 - Unburned mixture temperature
                                    << "\t" << fracVu_                  // 6 - Unburned volume fraction 
                                    << "\t" << fracMassU_               // 7 - Unburned mass fraction 
                                    << endl;
                                
            burnedMixAvValsPC       << runTime.timeName()
                                    << "\t" << Pb_                      // 2 - Burned mixture pressure 
                                    << "\t" << Vb_                      // 3 - Burned volume 
                                    << "\t" << massB_                   // 4 - Burned mass 
                                    << "\t" << Tb_                      // 5 - Burned mixture temperature
                                    << "\t" << fracVb_                  // 6 - Burned volume fraction 
                                    << "\t" << fracMassB_               // 7 - Burned mass fraction 
                                    << endl;           

        }
        
        
        //- Global data over the mixture inside main-chamber
        {
            scalar totEngineMass_ = fvc::domainIntegrate(rho).value();   //- Total engine mass
            
            scalar P_ = 0.0;        //- Pressure
            scalar V_ = 0.0;        //- Volume
            scalar mass_ = 0.0;     //- Mass
            scalar Vu_ = 0.0;       //- Unburned volume
            scalar Vb_ = 0.0;       //- Burned volume
            scalar VBal_ = 0.0;     //- Volume balance
            scalar massBal_ = 0.0;  //- Mass balance
            
            //- Inside unburned volume Vu_
            scalar Tu_ = 0.0;           //- Unburned mixture temperature
            scalar Pu_ = 0.0;           //- Unburned mixture pressure
            scalar massU_ = 0.0;        //- Unburned mass
            scalar fracVu_ = 0.0;       //- Unburned volume fraction
            scalar fracMassU_ = 0.0;    //- Unburned mass fraction
            
            //- Inside burned volume Vb_
            scalar Tb_ = 0.0;           //- Burned mixture temperature
            scalar Pb_ = 0.0;           //- Burned mixture pressure
            scalar massB_ = 0.0;        //- Burned mass
            scalar fracVb_ = 0.0;       //- Burned volume fraction
            scalar fracMassB_ = 0.0;    //- Burned mass fraction

            //- Iterate over all main-chamber cells
            forAll(chamberCells, j)
            {
                label celli = chamberCells[j];
                
                P_ += p[celli]*mesh.V()[celli];
                V_ += mesh.V()[celli];
                mass_ += rho[celli]*mesh.V()[celli];
                Vu_ += b[celli]*mesh.V()[celli];            //- evaulate if limit b between 0 and 1!
                Vb_ += (1.0 - b[celli])*mesh.V()[celli];
                
                Tu_ += T[celli]*b[celli]*rho[celli]*mesh.V()[celli];
                Pu_ += p[celli]*b[celli]*mesh.V()[celli];
                massU_ += b[celli]*rho[celli]*mesh.V()[celli];
                
                Tb_ += T[celli]*(1.0 - b[celli])*rho[celli]*mesh.V()[celli];
                Pb_ += p[celli]*(1.0 - b[celli])*mesh.V()[celli];
                massB_ += (1.0 - b[celli])*rho[celli]*mesh.V()[celli];
            }
            
            reduce(P_, sumOp<scalar>());
            reduce(V_, sumOp<scalar>());
            reduce(mass_, sumOp<scalar>());
            reduce(Vu_, sumOp<scalar>());
            reduce(Vb_, sumOp<scalar>());
            
            reduce(Tu_, sumOp<scalar>());
            reduce(Pu_, sumOp<scalar>());
            reduce(massU_, sumOp<scalar>());
            
            reduce(Tb_, sumOp<scalar>());
            reduce(Pb_, sumOp<scalar>());
            reduce(massB_, sumOp<scalar>());

            P_ /= V_;
            Tu_ /= massU_;
            Pu_ /= Vu_;
            Tb_ /= massB_;
            Pb_ /= Vb_;
            
            VBal_ = ((Vu_ + Vb_ - V_) / V_ ) * 100;                 //- Volume balance [%]
            massBal_ = ((massU_ + massB_ - mass_) / mass_ ) * 100;  //- Mass balance [%]
            
            fracVu_ = Vu_ / V_;
            fracMassU_ = massU_ / mass_;
            
            fracVb_ = Vb_ / V_;
            fracMassB_ = massB_ / mass_;

            Info << "mainChamber pressure [bar] = " << P_/1e5 << endl;
            Info << "mainChamber volume [cm3] = " << V_*1e6 << endl;
            Info << "mainChamber mass [mg] = " << mass_*1e6 << endl;
            Info << "total engine mass [mg] = " << totEngineMass_*1e6 << endl;
            Info << "mainChamber volume balance [%] = " << VBal_ << endl;
            Info << "mainChamber mass balance [%] = " << massBal_ << endl;
            
            Info << "mainChamber unburned volume [cm3] = " << Vu_*1e6 << endl;
            Info << "mainChamber unburned temperature [K] = " << Tu_ << endl;
            Info << "mainChamber unburned pressure [bar] = " << Pu_/1e5 << endl;
            Info << "mainChamber unburned mass [mg] = " << massU_*1e6 << endl;
            Info << "mainChamber unburned volume fraction [-] = " << fracVu_ << endl;
            Info << "mainChamber unburned mass fraction [-] = " << fracMassU_ << endl;
            
            Info << "mainChamber burned volume [cm3] = " << Vb_*1e6 << endl;
            Info << "mainChamber burned temperature [K] = " << Tb_ << endl;
            Info << "mainChamber burned pressure [bar] = " << Pb_/1e5 << endl;
            Info << "mainChamber burned mass [mg] = " << massB_*1e6 << endl;
            Info << "mainChamber burned volume fraction [-] = " << fracVb_ << endl;
            Info << "mainChamber burned mass fraction [-] = " << fracMassB_ << endl;

            
            globalMixAvValsMC       << runTime.timeName()
                                    << "\t" << P_                       // 2 - Pressure 
                                    << "\t" << V_                       // 3 - Volume 
                                    << "\t" << mass_                    // 4 - Mass
                                    << "\t" << totEngineMass_           // 5 - Total engine mass
                                    << "\t" << VBal_                    // 6 - Volume balance 
                                    << "\t" << massBal_                 // 7 - Mass balance 
                                    << endl;
                        
            unnburnedMixAvValsMC    << runTime.timeName()
                                    << "\t" << Pu_                      // 2 - Unburned mixture pressure 
                                    << "\t" << Vu_                      // 3 - Unburned volume 
                                    << "\t" << massU_                   // 4 - Unburned mass 
                                    << "\t" << Tu_                      // 5 - Unburned mixture temperature
                                    << "\t" << fracVu_                  // 6 - Unburned volume fraction 
                                    << "\t" << fracMassU_               // 7 - Unburned mass fraction 
                                    << endl;
                                
            burnedMixAvValsMC       << runTime.timeName()
                                    << "\t" << Pb_                      // 2 - Burned mixture pressure 
                                    << "\t" << Vb_                      // 3 - Burned volume 
                                    << "\t" << massB_                   // 4 - Burned mass 
                                    << "\t" << Tb_                      // 5 - Burned mixture temperature
                                    << "\t" << fracVb_                  // 6 - Burned volume fraction 
                                    << "\t" << fracMassB_               // 7 - Burned mass fraction 
                                    << endl;           

        }
        
        //- Global data over the mixture inside the cylinder (Closed valves domain)
        {
            scalar totEngineMass_ = fvc::domainIntegrate(rho).value();   //- Total engine mass
            
            scalar P_ = 0.0;        //- Pressure
            scalar V_ = 0.0;        //- Volume
            scalar mass_ = 0.0;     //- Mass
            scalar Vu_ = 0.0;       //- Unburned volume
            scalar Vb_ = 0.0;       //- Burned volume
            scalar VBal_ = 0.0;     //- Volume balance
            scalar massBal_ = 0.0;  //- Mass balance
            
            //- Inside unburned volume Vu_
            scalar Tu_ = 0.0;           //- Unburned mixture temperature
            scalar Pu_ = 0.0;           //- Unburned mixture pressure
            scalar massU_ = 0.0;        //- Unburned mass
            scalar fracVu_ = 0.0;       //- Unburned volume fraction
            scalar fracMassU_ = 0.0;    //- Unburned mass fraction
            
            //- Inside burned volume Vb_
            scalar Tb_ = 0.0;           //- Burned mixture temperature
            scalar Pb_ = 0.0;           //- Burned mixture pressure
            scalar massB_ = 0.0;        //- Burned mass
            scalar fracVb_ = 0.0;       //- Burned volume fraction
            scalar fracMassB_ = 0.0;    //- Burned mass fraction

            //- Iterate over all cylinder cells (closed valves domain)
            forAll(cylCells, j)
            {
                label celli = cylCells[j];
                
                P_ += p[celli]*mesh.V()[celli];
                V_ += mesh.V()[celli];
                mass_ += rho[celli]*mesh.V()[celli];
                Vu_ += b[celli]*mesh.V()[celli];            //- evaulate if limit b between 0 and 1!
                Vb_ += (1.0 - b[celli])*mesh.V()[celli];
                
                Tu_ += T[celli]*b[celli]*rho[celli]*mesh.V()[celli];
                Pu_ += p[celli]*b[celli]*mesh.V()[celli];
                massU_ += b[celli]*rho[celli]*mesh.V()[celli];
                
                Tb_ += T[celli]*(1.0 - b[celli])*rho[celli]*mesh.V()[celli];
                Pb_ += p[celli]*(1.0 - b[celli])*mesh.V()[celli];
                massB_ += (1.0 - b[celli])*rho[celli]*mesh.V()[celli];
            }
            
            reduce(P_, sumOp<scalar>());
            reduce(V_, sumOp<scalar>());
            reduce(mass_, sumOp<scalar>());
            reduce(Vu_, sumOp<scalar>());
            reduce(Vb_, sumOp<scalar>());
            
            reduce(Tu_, sumOp<scalar>());
            reduce(Pu_, sumOp<scalar>());
            reduce(massU_, sumOp<scalar>());
            
            reduce(Tb_, sumOp<scalar>());
            reduce(Pb_, sumOp<scalar>());
            reduce(massB_, sumOp<scalar>());

            P_ /= V_;
            Tu_ /= massU_;
            Pu_ /= Vu_;
            Tb_ /= massB_;
            Pb_ /= Vb_;
            
            VBal_ = ((Vu_ + Vb_ - V_) / V_ ) * 100;                 //- Volume balance [%]
            massBal_ = ((massU_ + massB_ - mass_) / mass_ ) * 100;  //- Mass balance [%]
            
            fracVu_ = Vu_ / V_;
            fracMassU_ = massU_ / mass_;
            
            fracVb_ = Vb_ / V_;
            fracMassB_ = massB_ / mass_;

            Info << "cylinder pressure [bar] = " << P_/1e5 << endl;
            Info << "cylinder volume [cm3] = " << V_*1e6 << endl;
            Info << "cylinder mass [mg] = " << mass_*1e6 << endl;
            Info << "total engine mass [mg] = " << totEngineMass_*1e6 << endl;
            Info << "cylinder volume balance [%] = " << VBal_ << endl;
            Info << "cylinder mass balance [%] = " << massBal_ << endl;
            
            Info << "cylinder unburned volume [cm3] = " << Vu_*1e6 << endl;
            Info << "cylinder unburned temperature [K] = " << Tu_ << endl;
            Info << "cylinder unburned pressure [bar] = " << Pu_/1e5 << endl;
            Info << "cylinder unburned mass [mg] = " << massU_*1e6 << endl;
            Info << "cylinder unburned volume fraction [-] = " << fracVu_ << endl;
            Info << "cylinder unburned mass fraction [-] = " << fracMassU_ << endl;
            
            Info << "cylinder burned volume [cm3] = " << Vb_*1e6 << endl;
            Info << "cylinder burned temperature [K] = " << Tb_ << endl;
            Info << "cylinder burned pressure [bar] = " << Pb_/1e5 << endl;
            Info << "cylinder burned mass [mg] = " << massB_*1e6 << endl;
            Info << "cylinder burned volume fraction [-] = " << fracVb_ << endl;
            Info << "cylinder burned mass fraction [-] = " << fracMassB_ << endl;

            
            globalMixAvValsCyl      << runTime.timeName()
                                    << "\t" << P_                       // 2 - Pressure 
                                    << "\t" << V_                       // 3 - Volume 
                                    << "\t" << mass_                    // 4 - Mass
                                    << "\t" << totEngineMass_           // 5 - Total engine mass
                                    << "\t" << VBal_                    // 6 - Volume balance 
                                    << "\t" << massBal_                 // 7 - Mass balance 
                                    << endl;
                        
            unnburnedMixAvValsCyl   << runTime.timeName()
                                    << "\t" << Pu_                      // 2 - Unburned mixture pressure 
                                    << "\t" << Vu_                      // 3 - Unburned volume 
                                    << "\t" << massU_                   // 4 - Unburned mass 
                                    << "\t" << Tu_                      // 5 - Unburned mixture temperature
                                    << "\t" << fracVu_                  // 6 - Unburned volume fraction 
                                    << "\t" << fracMassU_               // 7 - Unburned mass fraction 
                                    << endl;
                                
            burnedMixAvValsCyl      << runTime.timeName()
                                    << "\t" << Pb_                      // 2 - Burned mixture pressure 
                                    << "\t" << Vb_                      // 3 - Burned volume 
                                    << "\t" << massB_                   // 4 - Burned mass 
                                    << "\t" << Tb_                      // 5 - Burned mixture temperature
                                    << "\t" << fracVb_                  // 6 - Burned volume fraction 
                                    << "\t" << fracMassB_               // 7 - Burned mass fraction 
                                    << endl;

            
            forAll(Y, ns)
            {
                
                Info << "Y " << Y[ns].name() << ", mass = " << fvc::domainIntegrate(rho*Y[ns]).value() << endl;
                
            }
           

        }
        
        
        //- Combustion regime calculations over the mixture inside pre- and main-chambers
        {
            //- Iterate over all pre-chamber cells
            forAll(preChamberCells, j)
            {
                label celli = preChamberCells[j];
                
                scalar bI_ = b[celli];
                
                if(bI_ > (bMinForCombReg-SMALL))
                {
                    scalar uprimeOverSuLimitI_ = uprimeOverSuLimit[celli];
                    scalar ltOverDeltaLThermI_ = ltOverDeltaLTherm[celli];
                    scalar ltOverDeltaL0I_ = ltOverDeltaL0[celli];
                    
                    scalar uprimeI_ = uprime[celli];
                    scalar SuLimitI_ = SuLimit[celli];
                    scalar ltI_ = lt[celli]*1e3;
                    scalar deltaLThermI_ = deltaLTherm[celli]*1e3;
                    scalar deltaL0I_ = deltaL0[celli]*1e3;
                    scalar TI_ = T[celli];
                    
                    combutionRegimesPC  << celli
                                        << "\t" << uprimeOverSuLimitI_      // 2 - uprime / SuLimit
                                        << "\t" << ltOverDeltaLThermI_      // 3 - lt / deltaLTherm 
                                        << "\t" << ltOverDeltaL0I_          // 4 - lt / deltaL0
                                        << "\t" << uprimeI_                 // 5 - Turbulence intensity
                                        << "\t" << SuLimitI_                // 6 - Laminar flame speed
                                        << "\t" << ltI_                     // 7 - Integral length scale
                                        << "\t" << deltaLThermI_            // 8 - Thermal flame thickness
                                        << "\t" << deltaL0I_                // 9 -  Flame thickness according to Gulder definition
                                        << "\t" << TI_                      // 10 -  Temperature
                                        << "\t" << bI_                      // 11 -  Regress variable
                                        << endl;
                }
            }
            
            //- Iterate over all main-chamber cells
            forAll(chamberCells, j)
            {
                label celli = chamberCells[j];
                
                scalar bI_ = b[celli];
                
                if(bI_ > (bMinForCombReg-SMALL))
                {
                    scalar uprimeOverSuLimitI_ = uprimeOverSuLimit[celli];
                    scalar ltOverDeltaLThermI_ = ltOverDeltaLTherm[celli];
                    scalar ltOverDeltaL0I_ = ltOverDeltaL0[celli];
                    
                    scalar uprimeI_ = uprime[celli];
                    scalar SuLimitI_ = SuLimit[celli];
                    scalar ltI_ = lt[celli]*1e3;
                    scalar deltaLThermI_ = deltaLTherm[celli]*1e3;
                    scalar deltaL0I_ = deltaL0[celli]*1e3;
                    scalar TI_ = T[celli];
                    
                    combutionRegimesMC  << celli
                                        << "\t" << uprimeOverSuLimitI_      // 2 - uprime / SuLimit
                                        << "\t" << ltOverDeltaLThermI_      // 3 - lt / deltaLTherm 
                                        << "\t" << ltOverDeltaL0I_          // 4 - lt / deltaL0
                                        << "\t" << uprimeI_                 // 5 - Turbulence intensity
                                        << "\t" << SuLimitI_                // 6 - Laminar flame speed
                                        << "\t" << ltI_                     // 7 - Integral length scale
                                        << "\t" << deltaLThermI_            // 8 - Thermal flame thickness
                                        << "\t" << deltaL0I_                // 9 -  Flame thickness according to Gulder definition
                                        << "\t" << TI_                      // 10 -  Temperature
                                        << "\t" << bI_                      // 11 -  Regress variable
                                        << endl;
                }
            }
            
            
            
            //- Iterate over all closed valves domain cells
            forAll(cylCells, j)
            {
                label celli = cylCells[j];
                
                scalar bI_ = b[celli];
                
                if(bI_ > (bMinForCombReg-SMALL))
                {
                    scalar uprimeOverSuLimitI_ = uprimeOverSuLimit[celli];
                    scalar ltOverDeltaLThermI_ = ltOverDeltaLTherm[celli];
                    scalar ltOverDeltaL0I_ = ltOverDeltaL0[celli];
                    
                    scalar uprimeI_ = uprime[celli];
                    scalar SuLimitI_ = SuLimit[celli];
                    scalar ltI_ = lt[celli]*1e3;
                    scalar deltaLThermI_ = deltaLTherm[celli]*1e3;
                    scalar deltaL0I_ = deltaL0[celli]*1e3;
                    scalar TI_ = T[celli];
                    
                    combutionRegimesCyl << celli
                                        << "\t" << uprimeOverSuLimitI_      // 2 - uprime / SuLimit
                                        << "\t" << ltOverDeltaLThermI_      // 3 - lt / deltaLTherm 
                                        << "\t" << ltOverDeltaL0I_          // 4 - lt / deltaL0
                                        << "\t" << uprimeI_                 // 5 - Turbulence intensity
                                        << "\t" << SuLimitI_                // 6 - Laminar flame speed
                                        << "\t" << ltI_                     // 7 - Integral length scale
                                        << "\t" << deltaLThermI_            // 8 - Thermal flame thickness
                                        << "\t" << deltaL0I_                // 9 -  Flame thickness according to Gulder definition
                                        << "\t" << TI_                      // 10 -  Temperature
                                        << "\t" << bI_                      // 11 -  Regress variable
                                        << endl;
                }
            }
        
        }   

    
        //#include "writeFields.H" //<---- SISTEMARE!!
                
    }

    Info<< "End\n" << endl;

    return(0);
}


// ************************************************************************* //
