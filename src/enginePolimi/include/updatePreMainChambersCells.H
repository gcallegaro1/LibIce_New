// * * * * Update pre- and main-chambers cellZones for PRE-CHAMBER ENGINE configurations * * * * //

label prechamberZoneIndex = mesh.cellZones().findZoneID(prechamberZoneName);
label cylZoneIndex = mesh.cellZones().findZoneID(cylZoneName);

isPrechamber.setSize(rho.size(), false);
isCyl.setSize(rho.size(), false);



//--> Define cylinder cellZone and update cylinder cells (pre-chamber + main-chamber)
label nCylCells = 0;            //- Cylinder (pre-chamber + main-chamber)

if(cylZoneIndex > -1)
{
    const cellZone& cylZone = mesh.cellZones()[cylZoneIndex];
    
    //- Update cylinder cells
    forAll(cylZone, pzi)
    {
        cylCells.append(cylZone[pzi]);
        isCyl[cylZone[pzi]] = true;
        nCylCells++;
    }     
}
else
{
    //- The whole mesh is considered as cylinder (pre-chamber + main-chamber)
    forAll(isCyl, celli)
    {
        cylCells.append(celli);
        isCyl[celli] = true;
        nCylCells++;
    }
}

cylCells.setSize(nCylCells);
reduce(nCylCells, sumOp<label>());
    


//--> Prechamber
if(prechamberZoneIndex > -1)
{
    //--- Define number of cells inside each zone
    label nPreChamberCells = 0;     //- Pre-chamber
    label nChamberCells = 0;        //- Main-chamber
    label totCells = 0;             //- Whole mesh
    
    
    
    //--- Define preChamber cellZone and update preChamber cells
    const cellZone& prechamberZone = mesh.cellZones()[prechamberZoneIndex];

    forAll(prechamberZone, pzi)
    {
        preChamberCells.append(prechamberZone[pzi]);
        isPrechamber[prechamberZone[pzi]] = true;
        nPreChamberCells++;
    }
    
    preChamberCells.setSize(nPreChamberCells);

    
    
    //--- Update main chamber cells
    forAll(isPrechamber, celli)
    {
        if(isCyl[celli])
        {
            if(!isPrechamber[celli])
            {
                chamberCells.append(celli);   
                nChamberCells++; 
            }
        }
        
        totCells++;
    }
        
    chamberCells.setSize(nChamberCells);
    
    reduce(nPreChamberCells, sumOp<label>());
    reduce(nChamberCells, sumOp<label>());
    reduce(totCells, sumOp<label>());
    
    Info << "Updated pre- and main-chambers cellZones:" << endl;
    Info << "    preChamberCells size = " << nPreChamberCells << endl;
    Info << "    chamberCells size = " << nChamberCells << endl;
    Info << "    cylinderCells (preChamber + chamber) size = " << nCylCells << endl;
    Info << "    total mesh domain size = " << totCells << endl;
}



if
(
    cylZoneIndex > -1
    &&
    !(prechamberZoneIndex > -1)
)
{
    label totCells = 0;             //- Whole mesh
    
    forAll(isCyl, celli)
    {      
        totCells++;
    }
    
    reduce(totCells, sumOp<label>());
    
    Info << "Updated cylinder cellZone:" << endl;
    Info << "    cylinderCells size = " << nCylCells << endl;
    Info << "    total mesh domain size = " << totCells << endl;
}



