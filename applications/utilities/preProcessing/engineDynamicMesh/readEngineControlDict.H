// ****** READ "system/engineControlDict" and create multiCycleEngineTimeEvo

//- Read engineControlDict dictionary
fileName controlFileName(args.rootPath()+"/"+args.caseName()+"/system/engineControlDict");
IFstream engineControlFile(controlFileName);

dictionary engineControlDict(engineControlFile);


//- Create multiCycleEngineTimeEvo
multiCycleEngineTimeEvo engineCycles
(
    engineControlDict,
    Time::controlDictName,
    args.rootPath(),
    args.caseName()
);



//- Create fullCycleInfo file
fileName FCInfoFileName(args.rootPath()+"/"+args.caseName()+"/fullCycleInfo.txt");

bool FCInfoFileExists(false); 
FCInfoFileExists = fileExist(FCInfoFileName, false);

if(!FCInfoFileExists)
{
    //- If not exists, create it!
    string cmd = "touch "+FCInfoFileName;
    systemc(cmd);
}



//------ READ entries

//- What is the folder name of the initial "default" case?
word initialCase = engineControlDict.lookup("initialCase");


//- What is the STL name of the engine with:
//  a) piston at TDC
//  b) valves at minimum lift?
word engineSTLName(engineControlDict.lookupOrDefault<word>("engineSTLName", "engineSTL"));


//- What is the name of the EXHAUST valve lift profile on which the engine phases need to be calculated?
word exhaustValveLiftProfileName(engineControlDict.lookupOrDefault<word>("exhaustValveLiftProfileName", "exhaustValveLift"));


//- What is the name of the INTAKE valve lift profile on which the engine phases need to be calculated?
word intakeValveLiftProfileName(engineControlDict.lookupOrDefault<word>("intakeValveLiftProfileName", "intakeValveLift"));


//- Do you want to calculate EVO,EVC,IVO,IVC from valvesLift laws?
Switch calcValvesOpenClose(engineControlDict.lookupOrDefault("calcValvesOpenClose",false)); //REMOVE ASAP!!


//- OpenFOAM version for running snappyHexMesh
word ofVersionForSnappyHexMesh(engineControlDict.lookup("OFVersionForSnappyHexMesh"));


//- Alternative installation prefix for OpenFOAM version for running snappyHexMesh
string ofPrefixForSnappyHexMesh(engineControlDict.lookupOrDefault<string>("OFPrefixForSnappyHexMesh", "none"));


//- Other generic additional prefixes needed by the user for running snappyHexMesh
string userPrefixForSnappyHexMesh(engineControlDict.lookupOrDefault<string>("userPrefixForSnappyHexMesh", "none"));


//- Do you need to use an hostFile?
Switch hostFile(engineControlDict.lookupOrDefault("useHostFile",false));

word hostName("");

if(hostFile)
{
    hostName = word(engineControlDict.lookup("hostFileName"));
}


//- Read if running meshing operations in parallel and the number of processors
Switch parallelRun(engineControlDict.lookupOrDefault("parallelRun",true));

label np = 0;

if(parallelRun)
{
    np = readScalar(engineControlDict.lookup("numberOfSubdomains"));
}



// * * Generic ports * * //

//- Are generic ports present? (for now NOT "intake" ones of 2-stroke engines) 
//  -> Detected in "activatePorts.H" providing inside engineControlDict the "portsActivePhases" engine phase list
Switch ports = false;
#include "activatePorts.H"



// * * Mesh generation * * //


//- Are intakePorts present instead of intake valves?
Switch intakePorts(engineCycles.engineDict().lookupOrDefault("intakePorts",false));


//- If ports/intakePorts available, do you want to create baffles before mesh motion?
Switch createBafflesBeforeMeshMotion(engineControlDict.lookupOrDefault("createBafflesBeforeMeshMotion",true));


//- Do you want a wedge mesh during the "compression" phase?
Switch wedgeMesh(engineControlDict.lookupOrDefault("wedgeMesh",false));


//- Do you want to try to go back in time for mesh generation, in case invalid mesh deformation?
bool goBackInTimeIfInvalidMesh(engineControlDict.lookupOrDefault("goBackInTimeIfInvalidMesh",false));


//- Which crank-angle interval to go back in time for mesh generation, in case invalid mesh deformation?
scalar backTimeInterval(engineControlDict.lookupOrDefault<scalar>("backTimeInterval", 0.5));



// * * Injection process * * //

#include "readInjectorFeatures.H"



// * * User-imposed times for dynamic mesh generation * * //

//- Define variable to store previous user-imposed time for dynamic mesh generation only
scalar OLDUserEndTimeForDynamicMesh = -1.0;


