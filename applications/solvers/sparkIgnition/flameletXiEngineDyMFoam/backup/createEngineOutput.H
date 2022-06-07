//ALREADY in createBasicLibICEOutput.H -------->
scalar angleOfSector = 0;
scalar nSectors = 1;

bool foundCyclics = false;

forAll(mesh.boundary(), patchi)
{
    if
    (
        !foundCyclics
        &&
        (
            isA<cyclicFvPatch>(mesh.boundary()[patchi])
            ||
            isA<cyclicAMIFvPatch>(mesh.boundary()[patchi])
        )
    )
    {
        foundCyclics = true;
        if(mesh.boundary()[patchi].size() > 0)
        {
            vector n = mesh.boundary()[patchi].Sf()[0];
            n /= mag(n);
            angleOfSector = 2.0 * ::acos(mag(n.y()));
        }
        else
        {
            foundCyclics = false;
        }
    }
}

forAll(mesh.boundary(), patchi)
{
    if(!foundCyclics && isA<wedgeFvPatch>(mesh.boundary()[patchi]))
    {
        foundCyclics = true;
        if(mesh.boundary()[patchi].size() > 0)
        {
            vector n = mesh.boundary()[patchi].Sf()[0];
            n /= mag(n);
            angleOfSector = 2.0 * ::acos(mag(n.y()));
        }
    }
}

reduce(foundCyclics, orOp<bool>());

if(!foundCyclics)
{
    angleOfSector = 2.0 * constant::mathematical::pi;
}

reduce(angleOfSector, maxOp<scalar>());

if(runTime.engineDict().found("angleOfSector"))
{
    angleOfSector = readScalar(runTime.engineDict().lookup("angleOfSector"));
    angleOfSector *= constant::mathematical::pi/180.0;
}


Info << "Computed angle of sector is = " << 180.0 * angleOfSector / constant::mathematical::pi << endl;

nSectors = 2.0 * constant::mathematical::pi / angleOfSector;

Info << "Mesh represents 1/" << nSectors << " of the combustion chamber" << endl;

Switch writeFullCylinderData(false);

if(runTime.engineDict().found("writeFullCylinderData"))
{
    writeFullCylinderData = Switch(runTime.engineDict().lookup("writeFullCylinderData"));
}
if(!writeFullCylinderData)
{
   nSectors = 1;
}
//<-------- ALREADY in createBasicLibICEOutput.H

fileName path = args.rootPath()+"/"+args.globalCaseName(); //ALREADY in createBasicLibICEOutput.H

OFstream massBal(path+"/massBal.Cyl"); //ALREADY in createBasicLibICEOutput.H as massBalOut
OFstream volume(path+"/vol.Cyl"); //ALREADY in createBasicLibICEOutput.H as cylVolOut
OFstream engineCoN(path+"/CoNum.Cyl"); //ALREADY in createBasicLibICEOutput.H as CoNumOut
OFstream RoHR(path+"/RoHR.Cyl");    //ALREADY in createLibICECombustionOutput.H
OFstream sootAv(path+"/sootAv.Cyl");    //ALREADY in createLibICECombustionOutput.H as sootCFDAv

OFstream cumRoHR(path+"/cumRoHR.Cyl");  //ALREADY in createLibICECombustionOutput.H
scalar globRoHR = 0.0;  //ALREADY in createLibICECombustionOutput.H


OFstream Pav(path+"/p.Cyl");    //<--- KEEP
OFstream Tav(path+"/t.Cyl");    //<--- KEEP
OFstream Tuav(path+"/tu.Cyl");  //<--- KEEP
OFstream kav(path+"/k.Cyl");    //<--- KEEP
OFstream epsav(path+"/eps.Cyl");    //<--- KEEP
OFstream uprimeav(path+"/uprime.Cyl");  //<--- KEEP
OFstream debugT(path+"/maxMin.t"); //<--- KEEP - ??
OFstream burntMass(path+"/burntMass.Cyl");  //<--- KEEP
OFstream fracBurnt(path+"/fracBurnt.Cyl");  //<--- KEEP


OFstream kUEnergyOut(path+"/kUEnergy.Cyl"); //ALREADY in createLibICEMixingOutput.H
OFstream airMassEntrainedOut(path+"/airMassEntrained.Cyl"); //ALREADY in createLibICEMixingOutput.H
OFstream mixingSummary(path+"/mixingSummary.Cyl"); //ALREADY in createLibICEMixingOutput.H
OFstream massInEquivValuesOut(path+"/massInEquivValues.Cyl"); //ALREADY in createLibICEMixingOutput.H
OFstream tempInEquivValuesOut(path+"/tempInEquivValues.Cyl"); //ALREADY in createLibICEMixingOutput.H
OFstream massFracInEquivValuesOut(path+"/massFracInEquivValues.Cyl"); //ALREADY in createLibICEMixingOutput.H
OFstream homogOut(path+"/homogIndex.Cyl"); //ALREADY in createLibICEMixingOutput.H


//ALREADY in createLibICECombustionOutput.H -------->
List<OFstream*> speciesMass(flamelets().outputSpecies().size());
List<OFstream*> speciesMol(flamelets().outputSpecies().size());
List<OFstream*> speciesMolDry(flamelets().outputSpecies().size());

mkDir(path/"species");

forAll(speciesMass, kk)
{
    speciesMass[kk] = new OFstream(path+"/species/"+flamelets().outputSpecies()[kk]+".mass");
}
forAll(speciesMass, kk)
{
    speciesMol[kk] = new OFstream(path+"/species/"+flamelets().outputSpecies()[kk]+".mol");
}
forAll(speciesMolDry, kk)
{
    speciesMolDry[kk] = new OFstream(path+"/species/"+flamelets().outputSpecies()[kk]+".molDry");
}
//<--------ALREADY in createLibICECombustionOutput.H


OFstream totHeatOut(path+"/totHeat.Cyl");   //ALREADY in createHeatTransferOutput.H
OFstream heat(path+"/heat.Cyl");            //ALREADY in createHeatTransferOutput.H as heatOut
OFstream sootMass(path+"/sootMass.Cyl");    //ALREADY in createLibICECombustionOutput.H as sootMassCFD

///ALREADY in createLibICECombustionOutput.H -------->
OFstream pollNO(path+"/dryNO.Cyl");
OFstream pollNOLib(path+"/dryNOLib.Cyl");
OFstream pollNOMix(path+"/dryNOMix.Cyl");
OFstream pollNOWet(path+"/NOWet.Cyl");
OFstream pollNOWetLib(path+"/NOWetLib.Cyl");
OFstream pollNOWetMix(path+"/NOWetMix.Cyl");
//<-------> ALREADY in createLibICECombustionOutput.H

OFstream NOxRRAv(path+"/RRNOx.Cyl");    //<--- KEEP
OFstream NOxMass(path+"/NOxMass.Cyl");  //<--- KEEP

//KEEP -------->
List<OFstream*> speciesTotMassOut(Y.size());

forAll(speciesTotMassOut, kk)
{
    speciesTotMassOut[kk] = new OFstream(path+"/tot"+Y[kk].name()+".mass");
}
//<-------- KEEP 

OFstream deltaMass(path+"/deltaMass.Cyl");  //ALREADY in createLibICECombustionOutput.H as deltaMassBomb

scalar totMass0 = fvc::domainIntegrate(rho).value(); //ALREADY in setInitialFlameletDomainAverageData.H

OFstream totFuel(path+"/totFuel.Cyl");      //ALREADY in createBasicLibICEOutput.H as fuelMassOut OR in createLibICECombustionOutput.H as totFuelBomb???
OFstream cylAhrr(path+"/cylAhrr.Cyl");      //ALREADY in createLibICECombustionOutput.H + ahrrOut for constant-volume cases (Bombs)
OFstream gammaCyl(path+"/gammaCyl.Cyl");    //ALREADY in createLibICECombustionOutput.H

OFstream cMaxOut(path+"/maxC.Cyl");         //ALREADY in createLibICECombustionOutput.H as maxCOut

OFstream cylWork(path+"/cylWork.Cyl");      //ALREADY in createLibICECombustionOutput.H

OFstream flameSurfOut(path+"/flameSurf.Cyl");   //<--- KEEP

scalar p0Work = p.weightedAverage(mesh.V()).value();    //ALREADY in setInitialFlameletDomainAverageData.H
scalar p1Work = p.weightedAverage(mesh.V()).value();    //ALREADY in setInitialFlameletDomainAverageData.H
scalar v0Work = gSum(mesh.V())*nSectors;                //ALREADY in setInitialFlameletDomainAverageData.H
scalar v1Work = gSum(mesh.V())*nSectors;                //ALREADY in setInitialFlameletDomainAverageData.H

scalar curWork = 0;         //ALREADY in createLibICECombustionOutput.H
scalar cumAhrrWork = 0;     //ALREADY in createLibICECombustionOutput.H
scalar curAhrrWork = 0;     //ALREADY in createLibICECombustionOutput.H


OFstream flameWrinklingOut(path+"/flameWrinkling.Cyl"); //<--- KEEP and MERGE with XiOut
OFstream XiOut(path+"/Xi.Cyl"); //<--- KEEP

//- Predicted flame radius for computing averaged features on surrounding fresh mixture
OFstream predictFRad(path+"/predictedFlameRadius.Bomb"); //<--- REMOVE because useless (already included in Xi.Cyl)

OFstream fkernelOut(path+"/flameKernel.Cyl"); //<--- KEEP

Switch writeOutputFolder(true); //<--- REMOVE because useless 

if(runTime.engineDict().found("writeOutputFolder")) //<--- REMOVE because useless 
{
    writeOutputFolder = Switch(runTime.engineDict().found("writeOutputFolder")); //<--- REMOVE because useless 
}


