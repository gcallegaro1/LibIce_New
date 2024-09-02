//- Handle noOverlap as compression for STL files
enginePhase currentPhaseToSTLCopy;

if(currentPhase==NO_OVERLAP)
{
    currentPhaseToSTLCopy = COMPRESSION;
}
else
{
    currentPhaseToSTLCopy = currentPhase;
}


//- Define current phase name and STL
string currPhaseSTLName = word(enginePhaseName[currentPhaseToSTLCopy])+".stl";
string currPhaseName = word(enginePhaseName[currentPhase]);


//- Handle STL name if new geometries have to be meshed with a gas injection, if present
if(gasInjection && injectorMeshes)
{
    string currPhaseNameWithInjectionToSTLCopy;
    
    if(injPhase)
    {
        currPhaseNameWithInjectionToSTLCopy = word(enginePhaseName[currentPhaseToSTLCopy])+"Injection";
        
        Info<< nl << "    Meshes during injection generated with '"+currPhaseNameWithInjectionToSTLCopy+".stl' file" << endl;
    }
    else
    {
        currPhaseNameWithInjectionToSTLCopy = word(enginePhaseName[currentPhaseToSTLCopy]);
    }
    
    currPhaseSTLName = currPhaseNameWithInjectionToSTLCopy+".stl"; 
}

if(debug)
{
    Info<< "--------------------------------" << endl;
    Info<< "    Current phase name: " << currPhaseName << endl;
    Info<< "    Current phase STL name: " << currPhaseSTLName << endl;
    Info<< "--------------------------------" << endl;
}
