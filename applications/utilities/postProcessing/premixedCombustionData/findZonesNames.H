// * * * * Find zones names * * * * //

bool foundPrechamber(false);
word prechamberZoneName("zeroCells");   //pre-chamber

bool foundCylZone(false);
word cylZoneName("zeroCells");          //whole cylinder (pre-chamber + main-chamber), in case the user wants to simulate a full-cycle including intake/exhaust ducts


//- Cylinder (pre-chamber + main-chamber)
if
(
    #ifdef _isEngineSolver
        runTime.engineDict().found("cylinderZoneName")
    #else
        combustionProperties.found("cylinderZoneName")
    #endif
)
{
    //- Read cylinder zone name (pre-chamber + main-chamber)
    #ifdef _isEngineSolver
        cylZoneName = word(runTime.engineDict().lookup("cylinderZoneName"));
    #else
        cylZoneName = word(combustionProperties.lookup("cylinderZoneName"));
    #endif


    Info << "Cylinder (pre-chamber + main-chamber) zone name declared as : " << cylZoneName << endl;
    
    
    //- Define cylinder flag (pre-chamber + main-chamber)
    foundCylZone = true;
    
    
    //- Detect cylinder cellZone (pre-chamber + main-chamber)    
    label cylZoneID = mesh.cellZones().findZoneID(cylZoneName);

    if(cylZoneID > -1)
    {
        Info << "Found cylinder zone (pre-chamber + main-chamber) called : " << cylZoneName << endl;
    }
    else
    {
        FatalErrorIn(args.executable())
            << "NOT found cylinder zone (pre-chamber + main-chamber) called : " << cylZoneName << nl << nl
            << "----> DEFINE it (e.g. with topoSet utility) before running the simulation!" << nl << nl
            << exit(FatalError);
    }
}
else
{
    Info << "Cylinder (pre-chamber + main-chamber) zone name will be the whole computational mesh." << endl;  
}  
    

//- Prechamber    
if
(
    #ifdef _isEngineSolver
        runTime.engineDict().found("prechamberZoneName")
    #else
        combustionProperties.found("prechamberZoneName")
    #endif
)
{
    //- Read prechamber zone name
    #ifdef _isEngineSolver
        prechamberZoneName = word(runTime.engineDict().lookup("prechamberZoneName"));
    #else
        prechamberZoneName = word(combustionProperties.lookup("prechamberZoneName"));
    #endif

    Info << "Prechamber zone name declared as : " << prechamberZoneName << endl;

    
    //- Define prechamber flags
    foundPrechamber = true;

    
    //- Detect prechamber cellZone
    
    label prechamberZoneID = mesh.cellZones().findZoneID(prechamberZoneName);

    if(prechamberZoneID > -1)
    {
        Info << "Found prechamber zone called : " << prechamberZoneName << endl;
    }
    else
    {
        FatalErrorIn(args.executable())
            << "NOT found prechamber zone called : " << prechamberZoneName << nl << nl
            << "----> DEFINE it (e.g. with topoSet utility) before running the simulation!" << nl << nl
            << exit(FatalError);
    }
}
