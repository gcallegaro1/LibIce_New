// **** Copy files and dicts necessary for the desired mesh generation

Info<< "--------------------------------" << endl;
Info<< tab << "Copying files and dictionaries for the mesh generation with '" << dynamicMeshApproachName[currDynamicMesh] << "' approach" << nl << endl;

//- Copy the whole initialCase
cmd = "cp -r " + initialCase + " "+caseName;               
Info << "cmd = " << cmd << endl;
systemc(cmd);




// * * Remove useless files and dicts and copy what is really necessary

if(meshTest)
{
    //- --> Remove "0" folder ONLY if under mesh testing
    cmd = "rm -rf "+caseName+"/0";
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
}
else
{
    //- --> Remove all initial fields before creating initial mesh
    //      to avoid errors in case patches are not found.
    cmd = "rm -rf "+caseName+"/0/*";
    Info << "cmd = " << cmd << endl;
    systemc(cmd);

    //- --> Rename "0" folder to angleTime
    cmd = "mv "+caseName+"/0 "+caseName+"/"+angleTime;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
}



//- --> Clean "constant" folder
cmd = "mv "+caseConstantFolder+"/engineGeometry ";
cmd += caseConstantFolder+"/fvOptions ";
cmd += caseConstantFolder+"/include ";
cmd += caseConstantFolder+"/liftProfiles ";
cmd += caseConstantFolder+"/pistonFeaturesDict ";
cmd += caseConstantFolder+"/portFeaturesDict ";
cmd += caseConstantFolder+"/refinementFeaturesDict ";
cmd += caseConstantFolder+"/valveFeaturesDict ";
cmd += caseName;
systemc(cmd);
cmd = "rm -rf "+caseConstantFolder+"/*";
systemc(cmd);
cmd = "mv "+caseName+"/engineGeometry ";
cmd += caseName+"/fvOptions ";
cmd += caseName+"/include ";
cmd += caseName+"/liftProfiles ";
cmd += caseName+"/pistonFeaturesDict ";
cmd += caseName+"/portFeaturesDict ";
cmd += caseName+"/refinementFeaturesDict ";
cmd += caseName+"/valveFeaturesDict ";
cmd += caseConstantFolder;
systemc(cmd);


//- --> Copy the engineTopoChangerMesh from the 
//      "engineTopoChangerMeshDicts/fvMotionEngineMesh" folder
cmd = "cp constant/include/engineTopoChangerMeshDicts/";
cmd += userDefDynamicMeshApproach+"/engineTopoChangerMesh ";
cmd += caseConstantFolder+"/include/engineTopoChangerMesh";
Info << "cmd = " << cmd << endl;
systemc(cmd);


//- --> Clean "system" folder
cmd = "mv "+caseSystemFolder+"/functionObjects ";
cmd += caseSystemFolder+"/decomposeParDict ";
cmd += caseSystemFolder+"/fvSchemes ";
cmd += caseSystemFolder+"/fvSolution ";
cmd += caseSystemFolder+"/meshControl ";
cmd += caseSystemFolder+"/numberOfProcessors ";
cmd += caseName;
systemc(cmd);
cmd = "rm -rf "+caseSystemFolder+"/*";
systemc(cmd);
cmd = "mv "+caseName+"/functionObjects ";
cmd += caseName+"/decomposeParDict ";
cmd += caseName+"/fvSchemes ";
cmd += caseName+"/fvSolution ";
cmd += caseName+"/meshControl ";
cmd += caseName+"/numberOfProcessors ";
cmd += caseSystemFolder;
systemc(cmd);


//- --> Copy the controlDict from the template
cmd = "cp system/include/controlDictTemplate ";
cmd += caseSystemFolder+"/controlDict";
Info << "cmd = " << cmd << endl;
systemc(cmd);






// * * Prepare files and dict for STL generation

//- --> Create triSurface subfolder
cmd = "mkdir "+caseConstantFolder+"/triSurface";   
Info << "cmd = " << cmd << endl;
systemc(cmd);


/* //<------- DEPRECATED entries - TO BE REMOVED!!

//- --> Create the link to the raw STL file, which needs to be moved
cmd = "ln -sf ../../../../constant/triSurface/"+currPhaseSTLName+" ";
cmd += caseConstantFolder+"/triSurface/"+currPhaseSTLName;
Info << "cmd = " << cmd << endl;
systemc(cmd);


//- --> Copy the createEngineSTLDict
cmd = "cp system/include/createEngineSTLDict/createEngineSTLDict_";
if(gasInjection && injectorMeshes && injPhase)
{
    cmd += currPhaseNameWithInjection;
}
else
{
    cmd += word(enginePhaseName[currentPhase]);
}
cmd += " "+caseSystemFolder+"/createEngineSTLDict";
Info << "cmd = " << cmd << endl;
systemc(cmd);

*///<------- DEPRECATED entries - TO BE REMOVED!!



// * * Prepare files and dict for the background mesh generation

//- --> Copy "blockMeshDict" from "baseMesh/system" folder for mesh generation
cmd = "ln -sf ../../../system/meshControl/blockMeshDict "+caseSystemFolder;
Info << "cmd = " << cmd << endl;
systemc(cmd);


//- --> Copy the "surfaceFeaturesDict" for mesh control
cmd = "ln -sf ../../../system/include/surfaceFeaturesDict "+caseSystemFolder;
Info << "cmd = " << cmd << endl;
systemc(cmd);


//- --> Detected the current time snappyHexMeshDict
bool debug = false; //REMOVE when embedded as terminal entry to the utility
bool writeOnlyCommands = false; //REMOVE when embedded as terminal entry to the utility  

word pathForSnappyDicts = "system/meshControl/snappyHexMeshDict/";
const char *pathForSnappyDictsChar = (pathForSnappyDicts).c_str();
#include "readUserSnappyDicts.H"

//- --> Copy the detected snappyHexMeshDict
cmd = "cp system/meshControl/snappyHexMeshDict/"+userDefSnappyDict+" ";
cmd += caseSystemFolder+"/snappyHexMeshDict";
Info << "cmd = " << cmd << endl;
systemc(cmd);




// * * Files and dict for "extrudeMesh"

if(wedgeMesh)
{
    //- --> Copy "extrudeMeshDict" from "baseMesh/system" folder for mesh generation
    cmd = "ln -sf ../../../system/meshControl/extrudeMeshDict "+caseSystemFolder;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
}




// * * Files and dict for "changeDictionary"

//- --> Copy the changeDictionaryDict
cmd = "cp system/meshControl/changeDictionaryDict/changeDictionaryDict_";
if(gasInjection && injPhase)
{
    //- To be done always in case of injection, 
    //  also if the mesh is not generated specifically for the injection process.
    cmd += currPhaseNameWithInjection;
}
else
{
    cmd += word(enginePhaseName[currentPhase]);
}
cmd += " "+caseSystemFolder+"/changeDictionaryDict";
Info << "cmd = " << cmd << endl;
systemc(cmd);




// * * Files and dict for "topoSet"

//- --> Copy the topoSetDict
word topoSetDictsPath = "system/include/topoSetDict"; 

if(intakePorts || ports)
{
    topoSetDictsPath = topoSetDictsPath+"/ports";
}

cmd = "cp "+topoSetDictsPath+"/topoSetDict_";
if(gasInjection && injectorMeshes && injPhase)
{
    cmd += currPhaseNameWithInjection;
}
else
{
    cmd += word(enginePhaseName[currentPhase]);
}
cmd += " "+caseSystemFolder+"/topoSetDict";
Info << "cmd = " << cmd << endl;
systemc(cmd);




// * * Files and dict for "createPatch"

//- --> Copy the createPatchDict
cmd = "cp system/meshControl/createPatchDict/createPatchDict_";
if(gasInjection && injectorMeshes && injPhase)
{
    cmd += currPhaseNameWithInjection;
}
else
{
    cmd += word(enginePhaseName[currentPhase]);
}
cmd += " "+caseSystemFolder+"/createPatchDict";
Info << "cmd = " << cmd << endl;
systemc(cmd);




// * * Files and dict for baffles generation

//- --> Copy the createPatchDictForBaffles, the topoSetDict_faceZones and the createBafflesDict, if necessary
if(intakePorts)
{
    word currPhaseName = word(enginePhaseName[currentPhase]);
    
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
    
    word currPhaseName = word(enginePhaseName[currentPhase]);
    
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



/* //<------- DEPRECATED entries - TO BE REMOVED!!

// * * Modfiy engineControlDict to create STL at imposed crankAngle (ONLY for mesh tests)

if(meshTest)
{
    //- --> Read, modify and write the "createEngineSTLDict" dictionary to specify the crankAngle as user-defined dictionary entry.
    fileName    createEngineSTLFileName(args.rootPath()+"/"+args.caseName()+"/"+caseSystemFolder+"/createEngineSTLDict");
    fileName    tempCreateEngineSTLFileName(args.rootPath()+"/"+args.caseName()+"/"+caseSystemFolder+"/createEngineSTLDict_meshTest");

    cmd = "cp " + createEngineSTLFileName + " " + tempCreateEngineSTLFileName;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);

    IOdictionary tempCreateEngineSTLDict
    (
        IOobject
        (
            "createEngineSTLDict_meshTest",
            args.rootPath()+"/"+args.caseName()+"/"+caseSystemFolder,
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
    word angleString = "("+angleTime+")";


    tempCreateEngineSTLDict.remove("crankAngles");
    //tempCreateEngineSTLDict.add("crankAngles",testAngle); <--- MODIFY TO WRITE A LIST when createEngineSTL will read a list!
    tempCreateEngineSTLDict.add("crankAngles",angleString);

    tempCreateEngineSTLDict.regIOobject::write();
    //OFstream engineSTLDictStream(args.rootPath()+"/"+args.caseName()+"/"+caseSystemFolder+"/include/createEngineSTLDict_"+currPhaseName+"_temp");
    //tempCreateEngineSTLDict.writeData(engineSTLDictStream);

    cmd = "mv 0/createEngineSTLDict_meshTest";
    cmd += " "+caseSystemFolder;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);

    cmd = "rm -rf 0";
    Info << "cmd = " << cmd << endl;
    systemc(cmd);
}

*///<------- DEPRECATED entries - TO BE REMOVED!!

