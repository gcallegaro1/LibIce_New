
    fvScalarMatrix jetEqn
    (
        fvm::ddt(rho, jetT)
      + mvConvection->fvmDiv(phi, jetT)
      - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), jetT)
    );

    label prechamberZoneIndex = mesh.cellZones().findZoneID(prechamberZoneName);
    
    DynamicList<label> cellsForJet;
    scalarField jetSetCells;

    if(prechamberZoneIndex > -1)
    {
        Info << "Setting jet fields" << endl;
        
        const cellZone& prechamberZone = mesh.cellZones()[prechamberZoneIndex];
   
        forAll(prechamberZone, pzi)
        {
            label celli = prechamberZone[pzi];
            cellsForJet.append(celli);
            jetSetCells.append(1.0);
        }
        
        labelList cellsToSet = cellsForJet.shrink();
        jetEqn.setValues(cellsToSet, jetSetCells);
        
        Info << "Completed jet fields set" << endl;   
    }
 
    if(ign.ignited())
    {
        jetEqn.solve("Yi");
    }
