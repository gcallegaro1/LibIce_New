// * * * * Update pre- and main-chambers cellZones for PRE-CHAMBER ENGINE configurations * * * * //

label prechamberZoneIndex = mesh.cellZones().findZoneID(prechamberZoneName);

isPrechamber.setSize(rho.size(), false);

if(prechamberZoneIndex > -1)
{
    const cellZone& prechamberZone = mesh.cellZones()[prechamberZoneIndex];
    
    label nPreChamberCells = 0;
    label nChamberCells = 0;
    label totCells = 0;
    
    //- Update preChamber cells
    forAll(prechamberZone, pzi)
    {
        preChamberCells.append(prechamberZone[pzi]);
        isPrechamber[prechamberZone[pzi]] = true;
        nPreChamberCells++;
    }
    
    preChamberCells.setSize(nPreChamberCells);
    
    //- Update main chamber cells
    forAll(isPrechamber, celli)
    {
        if(!isPrechamber[celli])
        {
            chamberCells.append(celli);   
            nChamberCells++; 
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
    Info << "    total mesh domain size = " << totCells << endl;
}



