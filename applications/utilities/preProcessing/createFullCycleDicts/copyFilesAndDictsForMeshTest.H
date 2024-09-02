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
if(gasInjection)
{
    cmd += caseConstantFolder+"/injectorLift* ";
}
cmd += caseName;
systemc(cmd,debug,writeOnlyCommands);
cmd = "rm -rf "+caseConstantFolder+"/*";
systemc(cmd,debug,writeOnlyCommands);
cmd = "mv "+caseName+"/engineGeometry ";
cmd += caseName+"/exhaustValveLift ";
cmd += caseName+"/include ";
cmd += caseName+"/intakeValveLift ";
if(gasInjection)
{
    cmd += caseName+"/injectorLift* ";
}
cmd += caseConstantFolder;
systemc(cmd,debug,writeOnlyCommands);


//- --> Create soft link to "baseMesh/constant/triSurface" folder of "enginePhaseInjection.stl" file
if(gasInjection && injectorMeshes && injPhase)
{
    cmd = "ln -s ../../../constant/triSurface/"+currPhaseNameWithInjection+".stl ";
    cmd += "baseMesh/constant/triSurface/"+currPhaseNameWithInjection+".stl";
    systemc(cmd,debug,writeOnlyCommands);
}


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
cmd = "mv "+caseSystemFolder+"/include/createEngineSTLDict/createEngineSTLDict_";
if(gasInjection && injectorMeshes && injPhase)
{
    cmd += currPhaseNameWithInjection;
}
else
{
    cmd += currPhaseName;
}
cmd += " "+caseSystemFolder+"/include";
systemc(cmd,debug,writeOnlyCommands);
//Position the topoSetDict
if(intakePorts || ports)
{
    cmd = "mv "+caseSystemFolder+"/include/topoSetDict/ports/topoSetDict_";
    if(gasInjection && injectorMeshes && injPhase)
    {
        cmd += currPhaseNameWithInjection;
    }
    else
    {
        cmd += currPhaseName;
    }
    cmd += " "+caseSystemFolder+"/topoSetDict";
    systemc(cmd,debug,writeOnlyCommands);
}
else
{
    cmd = "mv "+caseSystemFolder+"/include/topoSetDict/topoSetDict_";
    if(gasInjection && injectorMeshes && injPhase)
    {
        cmd += currPhaseNameWithInjection;
    }
    else
    {
        cmd += currPhaseName;
    }
    cmd += " "+caseSystemFolder+"/topoSetDict";
    systemc(cmd,debug,writeOnlyCommands);
}
//Position the createPatchDictForBaffles, the topoSetDict_faceZones and the createBafflesDict, if necessary
if(intakePorts)
{
    //Position dictionaries only during intake and overlap, because intakePorts only are present
    if((currentPhase == INTAKE) || (currentPhase == OVERLAP))
    {
        #include "copyDictsForBaffles.H"
    }
}
else if(ports)
{               
    //Detect user-defined engine phases in which the baffles are active
    bool activePort = false;
    
    forAll(portsActivePhases, phaseI)
    {
        word userDefPhase = portsActivePhases[phaseI];
        if(userDefPhase == currPhaseName)
        {
            activePort = true;
            Info << "    ---> Ports are ACTIVE during " << userDefPhase << nl << endl;
            break;
        }
    }
    
    if(activePort)
    {
        #include "copyDictsForBaffles.H"
    }      
}
else
{
    // Do nothing
}
//Remove useless files
cmd = "mv "+caseSystemFolder+"/include/createEngineSTLDict_";
if(gasInjection && injectorMeshes && injPhase)
{
    cmd += currPhaseNameWithInjection;
}
else
{
    cmd += currPhaseName;
}
cmd += " "+caseSystemFolder;
systemc(cmd,debug,writeOnlyCommands);
cmd = "rm -rf "+caseSystemFolder+"/include/*";
systemc(cmd,debug,writeOnlyCommands);
cmd = "mv "+caseSystemFolder+"/createEngineSTLDict_";
if(gasInjection && injectorMeshes && injPhase)
{
    cmd += currPhaseNameWithInjection;
}
else
{
    cmd += currPhaseName;
}
cmd += " "+caseSystemFolder+"/include";
systemc(cmd,debug,writeOnlyCommands);


//- --> Copy "blockMeshDict" from "baseMesh/system" folder for mesh generation
cmd = "cp -r baseMesh/system/blockMeshDict "+caseSystemFolder;
systemc(cmd,debug,writeOnlyCommands);


if(wedgeMesh)
{
    //- --> Copy "extrudeMeshDict" from "baseMesh/system" folder for mesh generation
    cmd = "cp -r baseMesh/system/extrudeMeshDict "+caseSystemFolder;
    systemc(cmd,debug,writeOnlyCommands);
}


//- --> Copy "system/meshControl" folder and "system/numberOfProcessors" dictionary
cmd = "cp -r system/meshControl "+caseSystemFolder;
systemc(cmd,debug,writeOnlyCommands);
cmd = "cp -r system/numberOfProcessors "+caseSystemFolder;
systemc(cmd,debug,writeOnlyCommands);


//- --> Copy current phase "snappyHexMeshDict" and "surfaceFeaturesDict" for mesh control
{
    if(gasInjection && injectorMeshes && injPhase)
    {
        currPhaseName = currPhaseNameWithInjection;
    }
    
    word pathForSnappyDicts = "system/meshControl/snappyHexMeshDict/";
    const char *pathForSnappyDictsChar = "system/meshControl/snappyHexMeshDict/";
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
}

Info<< "--------------------------------" << endl;

