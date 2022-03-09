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

if(debug)
{
    Info<< "--------------------------------" << endl;
    Info<< "    Current phase name: " << currPhaseName << endl;
    Info<< "    Current phase STL name: " << currPhaseSTLName << endl;
    Info<< "--------------------------------" << endl;
}
