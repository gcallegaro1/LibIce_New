// **** Copy files and dicts necessary for the desired mesh test

Info<< "--------------------------------" << endl;
Info<< "    Copying files and dictionaries for the mesh test" << nl << endl;

//- Copy the whole initialCase
cmd = "cp -r " + initialCase + " "+caseName;               
systemc(cmd,debug,writeOnlyCommands);




//- Remove useless files and dicts and copy what is really necessary
//- --> Remove "0" folder
cmd = "rm -rf "+caseName+"/0";
systemc(cmd,debug,writeOnlyCommands);


//- --> Clean "constant" folder
cmd = "mv "+caseConstantFolder+"/engineGeometry ";
cmd += caseConstantFolder+"/exhaustValveLift ";
cmd += caseConstantFolder+"/include ";
cmd += caseConstantFolder+"/intakeValveLift ";
cmd += caseName;
systemc(cmd,debug,writeOnlyCommands);
cmd = "rm -rf "+caseConstantFolder+"/*";
systemc(cmd,debug,writeOnlyCommands);
cmd = "mv "+caseName+"/engineGeometry ";
cmd += caseName+"/exhaustValveLift ";
cmd += caseName+"/include ";
cmd += caseName+"/intakeValveLift ";
cmd += caseConstantFolder;
systemc(cmd,debug,writeOnlyCommands);


//- --> Copy "triSurface" folder from baseMesh and keep only the useful stl file
cmd = "cp -r baseMesh/constant/triSurface "+caseConstantFolder;
systemc(cmd,debug,writeOnlyCommands);

cmd = "mv "+caseConstantFolder+"/triSurface/"+currPhaseSTLName+" ";
cmd += caseConstantFolder;
systemc(cmd,debug,writeOnlyCommands);
cmd = "rm -rf "+caseConstantFolder+"/triSurface/*";
systemc(cmd,debug,writeOnlyCommands);
cmd = "mv "+caseConstantFolder+"/"+currPhaseSTLName+" ";
cmd += caseConstantFolder+"/triSurface";
systemc(cmd,debug,writeOnlyCommands);


//- --> Clean "system" folder
cmd = "mv "+caseSystemFolder+"/controlDict ";
cmd += caseSystemFolder+"/decomposeParDict ";
cmd += caseSystemFolder+"/fvSchemes ";
cmd += caseSystemFolder+"/fvSolution ";
cmd += caseName;
systemc(cmd,debug,writeOnlyCommands);
cmd = "rm -rf "+caseSystemFolder+"/*";
systemc(cmd,debug,writeOnlyCommands);
cmd = "mv "+caseName+"/controlDict ";
cmd += caseName+"/decomposeParDict ";
cmd += caseName+"/fvSchemes ";
cmd += caseName+"/fvSolution ";
cmd += caseSystemFolder;
systemc(cmd,debug,writeOnlyCommands);


//- --> Copy "system/include" folder, position the useful dictionaries and clean
cmd = "cp -r system/include "+caseSystemFolder;
systemc(cmd,debug,writeOnlyCommands);
//Position the createEngineSTLDict
cmd = "mv "+caseSystemFolder+"/include/createEngineSTLDict/createEngineSTLDict_"+currPhaseName;
cmd += " "+caseSystemFolder+"/include";
systemc(cmd,debug,writeOnlyCommands);
//Position the topoSetDict
if(intakePorts)
{
    cmd = "mv "+caseSystemFolder+"/include/topoSetDict/ports/topoSetDict_"+currPhaseName;
    cmd += " "+caseSystemFolder+"/topoSetDict";
    systemc(cmd,debug,writeOnlyCommands);
}
else
{
    cmd = "mv "+caseSystemFolder+"/include/topoSetDict/topoSetDict_"+currPhaseName;
    cmd += " "+caseSystemFolder+"/topoSetDict";
    systemc(cmd,debug,writeOnlyCommands);
}
//Position the createPatchDictForBaffles, the topoSetDict_faceZones and the createBafflesDict, if necessary
if(intakePorts)
{
    //Position dictionaries only during intake and overlap, because intakePorts only are present
    if((currentPhase == INTAKE) || (currentPhase == OVERLAP))
    {
        //Position createPatchDictForBaffles
        cmd = "mv "+caseSystemFolder+"/include/createPatchDictForBaffles/createPatchDictForBaffles_"+currPhaseName;
        cmd += " "+caseSystemFolder+"/createPatchDictForBaffles";
        systemc(cmd,debug,writeOnlyCommands);
        
        //Position topoSetDict_faceZones
        cmd = "mv "+caseSystemFolder+"/include/topoSetDict/ports/faceZones/topoSetDict_faceZones_"+currPhaseName;
        cmd += " "+caseSystemFolder+"/topoSetDict_faceZones";
        systemc(cmd,debug,writeOnlyCommands);
        
        //Position createBafflesDict
        cmd = "mv "+caseSystemFolder+"/include/createBafflesDict/createBafflesDict_"+currPhaseName;
        cmd += " "+caseSystemFolder+"/createBafflesDict";
        systemc(cmd,debug,writeOnlyCommands);
    }
}
//Remove useless files
cmd = "mv "+caseSystemFolder+"/include/createEngineSTLDict_"+currPhaseName+" ";
cmd += caseSystemFolder;
systemc(cmd,debug,writeOnlyCommands);
cmd = "rm -rf "+caseSystemFolder+"/include/*";
systemc(cmd,debug,writeOnlyCommands);
cmd = "mv "+caseSystemFolder+"/createEngineSTLDict_"+currPhaseName+" ";
cmd += caseSystemFolder+"/include";
systemc(cmd,debug,writeOnlyCommands);


//- --> Copy "blockMeshDict" from "baseMesh/system" folder for mesh generation
cmd = "cp -r baseMesh/system/blockMeshDict "+caseSystemFolder;
systemc(cmd,debug,writeOnlyCommands);


//- --> Copy "system/meshControl" folder and "system/numberOfProcessors" dictionary
cmd = "cp -r system/meshControl "+caseSystemFolder;
systemc(cmd,debug,writeOnlyCommands);
cmd = "cp -r system/numberOfProcessors "+caseSystemFolder;
systemc(cmd,debug,writeOnlyCommands);


//- --> Copy current phase "snappyHexMeshDict" and "surfaceFeaturesDict" for mesh control
#include "readUserSnappyDicts.H"

cmd = "cp system/meshControl/snappyHexMeshDict/"+userDefSnappyDict+" ";
cmd += caseSystemFolder+"/snappyHexMeshDict";
systemc(cmd,debug,writeOnlyCommands);
cmd = "cp baseMesh/system/surfaceFeaturesDict "+caseSystemFolder;
systemc(cmd,debug,writeOnlyCommands);


//- --> Copy current phase "createPatchDict" for create patch
cmd = "cp system/meshControl/createPatchDict/createPatchDict_"+currPhaseName+" ";
cmd += caseSystemFolder+"/createPatchDict";
systemc(cmd,debug,writeOnlyCommands);




//- Read, modify and write the "createEngineSTLDict_+currPhaseName" dictionary
fileName    createEngineSTLFileName(args.rootPath()+"/"+args.caseName()+"/"+caseSystemFolder+"/include/createEngineSTLDict_"+currPhaseName);
fileName    tempCreateEngineSTLFileName(args.rootPath()+"/"+args.caseName()+"/"+caseSystemFolder+"/include/createEngineSTLDict_"+currPhaseName+"_temp");

cmd = "cp " + createEngineSTLFileName + " " + tempCreateEngineSTLFileName;
systemc(cmd,debug,writeOnlyCommands);

IOdictionary tempCreateEngineSTLDict
(
    IOobject
    (
        "createEngineSTLDict_"+currPhaseName+"_temp",
        args.rootPath()+"/"+args.caseName()+"/"+caseSystemFolder+"/include",
        engineCycles.db(),
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);


//Modify entry "readCrankAnglesFrom"
word readCAFromEntry = "dict";

tempCreateEngineSTLDict.remove("readCrankAnglesFrom");
tempCreateEngineSTLDict.add("readCrankAnglesFrom",readCAFromEntry);

//Modify entry "crankAngles"
//scalarList testAngle(1);  <--- MODIFY TO WRITE A LIST when createEngineSTL will read a list!
//testAngle[0] = iTime; <--- MODIFY TO WRITE A LIST when createEngineSTL will read a list!
word angleString = "("+Foam::name(iTime)+")";


tempCreateEngineSTLDict.remove("crankAngles");
//tempCreateEngineSTLDict.add("crankAngles",testAngle); <--- MODIFY TO WRITE A LIST when createEngineSTL will read a list!
tempCreateEngineSTLDict.add("crankAngles",angleString);

tempCreateEngineSTLDict.regIOobject::write();
/*
OFstream engineSTLDictStream(args.rootPath()+"/"+args.caseName()+"/"+caseSystemFolder+"/include/createEngineSTLDict_"+currPhaseName+"_temp");
tempCreateEngineSTLDict.writeData(engineSTLDictStream);
*/

cmd = "mv 0/createEngineSTLDict_"+currPhaseName+"_temp";
cmd += " "+caseSystemFolder+"/include";
systemc(cmd,debug,writeOnlyCommands);

cmd = "rm -rf 0";
systemc(cmd,debug,writeOnlyCommands);

cmd = "cp " + tempCreateEngineSTLFileName + " " + createEngineSTLFileName;
systemc(cmd,debug,writeOnlyCommands);

cmd = "rm -rf "+tempCreateEngineSTLFileName;
systemc(cmd,debug,writeOnlyCommands);

Info<< "--------------------------------" << endl;

