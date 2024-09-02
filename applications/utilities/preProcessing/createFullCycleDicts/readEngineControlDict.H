// ****** READ system/engineControlDict

//- Do you want to calculate EVO,EVC,IVO,IVC from valvesLift laws?
Switch calcValvesOpenClose(engineControlDict.lookupOrDefault("calcValvesOpenClose",false)); //REMOVE ASAP!!


//- OpenFOAM version for running snappyHexMesh
word ofVersionForSnappyHexMesh(engineControlDict.lookup("OFVersionForSnappyHexMesh"));


//- Do you need to use an hostFile?
Switch hostFile(engineControlDict.lookupOrDefault("useHostFile",false));

word hostName("");

if(hostFile)
{
    hostName = word(engineControlDict.lookup("hostFileName"));
}


//- Read if running meshing operations in parallel and the number of processors
Switch parallelRun = engineControlDict.lookup("parallelRun");

label np = 0;

if(parallelRun)
{
    np = readScalar(engineControlDict.lookup("numberOfSubDomains"));
}


//- Are generic ports present? (for now NOT "intake" ones of 2-stroke engines) 
//  -> Detected in "activatePorts.H" providing inside engineControlDict the "portsActivePhases" engine phase list
Switch ports = false;
#include "activatePorts.H"


//- Are you simulating a two strokes engine?
Switch twoStrokesEngine(engineControlDict.lookupOrDefault("twoStrokesEngine",false)); 


//- Are intakePorts present instead of intake valves?
Switch intakePorts(engineCycles.engineDict().lookupOrDefault("intakePorts",false)); //- Are intakePorts present?


//- If intakePorts = true, do you want to create baffles before test mesh motion?
Switch createBafflesBeforeMeshMotion(engineControlDict.lookupOrDefault("createBafflesBeforeMeshMotion",false));


//- What is the folder name of the initial "default" case?
word initialCase = engineControlDict.lookup("initialCase");


//- Do you want a wedge mesh during the "compression" phase?
Switch wedgeMesh(engineControlDict.lookupOrDefault("wedgeMesh",false));



// * * Injection process * * //

#include "readInjectorFeatures.H"



