/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM; if not, write to the Free Software Foundation,
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

Application

    createFullCycleDicts

Description

    Set dictionaries for fullCycle handling (still under development)

\*---------------------------------------------------------------------------*/

#include "argList.H"

#include "DynamicList.H"

//OLD --->>>
#include "fvCFD.H"
#include "multiCycleEngineTime.H"
#include "IFstream.H"
#include "OFstream.H"

#include<fstream>
#include<iomanip>
#include<math.h>
#include <string>
#include <vector>
#include <dirent.h>

#include "graph.H" //<------ CHECK!! in options
#include "interpolateXY.H" //<------ CHECK!! in options

#include <sys/types.h>  //<------ CHECK!! in options
#include <sys/stat.h>   //<------ CHECK!! in options

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

enum enginePhase
{
    INTAKE,
    OVERLAP,
    NO_OVERLAP,
    EXHAUST,
    COMPRESSION
};

static const NamedEnum<enginePhase, 5> enginePhaseName;

//static bool mustGoOn = false;                   //CHECK IF USEFUL <-----
//static fileName progressFile = "progress.txt";  //CHECK IF USEFUL <-----

template<>
const char* Foam::NamedEnum<
    enginePhase, 5
    >::names[] =
{
    "intake",
    "overlap",
    "noOverlap",
    "exhaust",
    "compression"
};


int systemc(const std::string& command, bool funcDebug=false, bool writeOnly = false)
{
    if(funcDebug)
    {
        Info<< "    cmd: " << command << endl;
    }
    
    if(writeOnly)
    {
        return 1;
    }

    int res = -1;

    res = system(command);

    return res;
}


scalar roundScalar(scalar x, label placesAfterComma, bool funcDebug=false)
{
    scalar multiplier = ::pow(10.0, placesAfterComma);

    scalar y = round(x * multiplier) / multiplier;

    if(funcDebug)
    {
        Info<< "--------------------------------" << endl;
        Info<< "    Scalar: " << x << endl;
        Info<< "    Rounded to " << placesAfterComma << " places after comma to" << endl;
        Info<< "    Scalar: " << y << endl;
        Info<< "--------------------------------" << endl;
    }
            
    return y;
}


bool dirExist(word dirName)
{
    struct stat statbuf;

    string dirNameString(dirName);

    if (stat(dirNameString.c_str(), &statbuf) != -1)
    {
        if (S_ISDIR(statbuf.st_mode))
        {
            return true;
        }
        else
        {
            return false;
        }
    }
    else
    {
        return false;
    }

    return true;
}


bool emptyFile(std::ifstream& pFile)
{
    return pFile.peek() == std::ifstream::traits_type::eof();
}
    
    
bool identicalFiles(word filePathA, word filePathB, word basicFolderPath, bool funcDebug=false)
{
    //- Run "diff" command and print the output on a file
    string cmd = "diff "+filePathA;
    cmd += " "+filePathB;
    cmd += " > "+basicFolderPath+"/filesDiff";
    if(funcDebug)
    {
        Info << "cmd = " << cmd << endl;
    }
    systemc(cmd);
      
    //- Open the file and check if no differences are detected
    std::ifstream fileOut(basicFolderPath+"/filesDiff");
    bool isEmptyFile = emptyFile(fileOut);
    
    if(isEmptyFile)
    {
        Info << "    ---> Compared files are identical!" << nl << endl;
    }
    else
    {
        Info << "    ---> Compared files are different!" << nl << endl;
    }
    
    //- Remove the written output file
    cmd = "rm -rf "+basicFolderPath+"/filesDiff";
    if(funcDebug)
    {
        Info << "cmd = " << cmd << endl;
    }
    systemc(cmd);
    
    return isEmptyFile;
}




int main(int argc, char *argv[])
{ 
/* 
    argList::addNote
    (
        //ADD a description of the utility <-------
        "Transform (scale/rotate) a surface. "
        "Like transformPoints but for surfaces."
    );
*/  
    argList::addBoolOption
    (
        "mesh",
        "set dictionaries only for fullCycle mesh generation"
    );
    
    argList::addBoolOption
    (
        "init",
        "set dictionaries only for fullCycle initial conditions"
    );
    
    argList::addBoolOption
    (
        "debug",
        "show additional outputs for debug"
    );

    argList::addBoolOption
    (
        "writeOnlyCommands",
        "write only the commands, without executing them"
    );
    
    argList::addBoolOption
    (
        "meshTest",
        "create a caseX and set its dictionaries to test the mesh generation "
        "at the desired X crank angle"
    );
    
    argList::addBoolOption
    (
        "meshTest",
        "create a caseX and set its dictionaries to test the mesh generation "
        "at the desired X crank angle"
    );
    
    argList::addBoolOption
    (
        "topoSetTest",
        "check the topological sets after the meshTest"
    );
    
    argList::addBoolOption
    (
        "injectorMeshesTest",
        "check the mesh with the injector (available only when 'enginePhase' option is selected)"
    );
    
    argList::addOption
    (
        "crankAngle",
        "scalar",
        "desired value of X crank angle [deg] to test the mesh generation"
    );
    
    argList::addOption
    (
        "enginePhase",
        "word",
        "standard enginePhase STL to test the mesh generation"
    );

    argList::addBoolOption
    (
        "testMeshMotion",
        "check the mesh motion after the mesh generation process"
    );

    argList::addOption
    (
        "deltaTheta",
        "scalar",
        "time-step (CAD) for mesh motion"
    );

    argList::addOption
    (
        "durationToTest",
        "scalar",
        "angular interval (CAD) of maximum mesh deformation during mesh motion test"
    );
    
    argList::addBoolOption
    (
        "moveEngineTopoMesh",
        "use moveEngineTopoMesh to check the mesh motion"
    );
    
    argList::addBoolOption
    (
        "createBafflesTest",
        "check the generation of ACMI patches after the mesh generation process (available only for cases with intakePorts)"
    );
    
    argList::addBoolOption
    (
        "preservePortsMesh",
        "check if any portsMeshTest is already created and keep it if still valid (available only for cases with ports)"
    );
    
    argList::addOption
    (
        "additionalSTLSurf",
        "wordList",
        "list of names of additional STL files needed for the mesh generation '(nameSTL1 nameSTL2)'"
    );
    

    
    #include "setRootCase.H"
    #include "createFullCycleTime.H"
    #include "readEngineControlDict.H" 
    
    const bool meshOnly  = args.optionFound("mesh");
    const bool initCondOnly  = args.optionFound("init");
    const bool debug  = args.optionFound("debug");
    const bool meshTest  = args.optionFound("meshTest");
    const bool topoSetTest  = args.optionFound("topoSetTest");
    const bool injectorMeshesTest  = args.optionFound("injectorMeshesTest");
    const bool testMeshMotion  = args.optionFound("testMeshMotion");
    const bool writeOnlyCommands  = args.optionFound("writeOnlyCommands");
    const bool moveEngineTopoMeshTMM  = args.optionFound("moveEngineTopoMesh");
    const bool createBafflesTest  = args.optionFound("createBafflesTest");
    const bool preservePortsMesh  = args.optionFound("preservePortsMesh");
    const bool additionalSTLSurf  = args.optionFound("additionalSTLSurf");
    
    //- Read additional STL surfaces names, if provided
    DynamicList<word> additionaSTLSurfNames(0);
    
    if(additionalSTLSurf)
    {
        List<word> readSTLNames;
        args.optionReadIfPresent("additionalSTLSurf", readSTLNames);
        additionaSTLSurfNames.append(readSTLNames);
        
        Info<< "---> Read the following STL names to use for mesh generation: " << additionaSTLSurfNames << endl;
    }
    
    
    // need to immediately inizialize time-step and end time for mesh motion 
    // to prevent it does not work after performing the previous processes
    scalar dtMovingMesh = -GREAT;
    scalar durationToTest = -GREAT;

    if(testMeshMotion)
    {
        if (args.optionReadIfPresent("deltaTheta", dtMovingMesh) && args.optionReadIfPresent("durationToTest", durationToTest) && topoSetTest)
        { 
            //Do nothing
        }
        else if (!topoSetTest)
        {
            FatalErrorIn(args.executable())
                << "topoSetTest not activated, please specify:" << nl << nl
                << "    -topoSetTest"<< nl << nl
                << exit(FatalError);
        }
        else if (args.optionReadIfPresent("deltaTheta", dtMovingMesh))
        {
            FatalErrorIn(args.executable())
                << "No options supplied for durationToTest value, please specify:" << nl << nl
                << "    -durationToTest option" << nl << nl
                << exit(FatalError);
        }
        else if (args.optionReadIfPresent("durationToTest", durationToTest))
        {
            FatalErrorIn(args.executable())
                << "No options supplied for deltaTheta value, please specify:" << nl << nl
                << "    -deltaTheta option" << nl << nl
                << exit(FatalError);
        }
        else if (topoSetTest)
        {
            FatalErrorIn(args.executable())
                << "No options supplied for deltaTheta value and for durationToTest value, please specify:" << nl << nl
                << "    -deltaTheta option" << nl 
                << "    AND" << nl 
                << "    -durationToTest option"<< nl << nl
                << exit(FatalError);
        }
        else
        {
            FatalErrorIn(args.executable())
                << "No options supplied for deltaTheta value, for durationToTest value and topoSetTest not activated, please specify:" << nl << nl
                << "    -deltaTheta option" << nl 
                << "    AND" << nl 
                << "    -durationToTest option"<< nl
                << "    AND" << nl 
                << "    -topoSetTest"<< nl << nl
                << exit(FatalError);
        }          	
    }
    
    Info << "dtMovingMesh = " << dtMovingMesh << endl;
    Info << "durationToTest = " << durationToTest << endl;

    bool    exPhase(false);
    bool    inPhase(false);
    bool    overPhase(false);
    bool    compPhase(false);
    bool    noOverPhase(false);

    enginePhase currentPhase;
    
    scalar  EVO = 0;
    scalar  EVC = 0;
    scalar  IVO = 0;
    scalar  IVC = 0;
    
    scalar minCALimitCurrPhase = -1.0;
    scalar maxCALimitCurrPhase = -1.0;    
    
    //-- Injection process
    
    bool    injPhase(false);
    
    scalar  SOI = 0;
    scalar  EOI = 0;
    
    string currPhaseNameWithInjection;
    
    if(calcValvesOpenClose)//REMOVE ASAP!!
    {
        #include "calcValvesOpenClose.H"                //Calculate EVO,EVC,IVO,IVC from valvesLift laws //NEW
        //#include "updateDictsWithCalcValvesOpenClose.H" //Write EVO,EVC,IVO,IVC on engineControlDict //<------COMMENTED CHECK IF USEFUL <-----
    }
    else
    {
        EVO = readScalar(engineControlDict.lookup("EVO"));
        EVC = readScalar(engineControlDict.lookup("EVC"));
        IVO = readScalar(engineControlDict.lookup("IVO"));
        IVC = readScalar(engineControlDict.lookup("IVC"));
    }
    
    #include "rescaleEnginePhases.H" //Rescale engine phases whithin 0-720 interval
    
    //-- Injection process
    
    if(gasInjection)
    {
        if(calcInjectionStartEnd)
        {
            #include "calcInjectionStartEnd.H"                //Calculate SOI and EOI from injection profile
            //#include "updateDictsWithCalcInjectionStartEnd.H" //Write SOI and EOI on engineControlDict //<------COMMENTED CHECK IF USEFUL <-----
        }
        else
        {
            SOI = readScalar(engineControlDict.lookup("SOI"));
            EOI = readScalar(engineControlDict.lookup("EOI"));
        }
        
        #include "rescaleInjectionStartEnd.H" //Rescale SOI and EOI whithin 0-720 interval
    }
    
    // * * * * *  2-strokes engine  * * * * * * //
    
    #include "twoStrokesEnginePhases.H"

    #include "twoStrokesInjectionStartEnd.H"
    
    // * * * * * * * * * * * * * * * * * * * * //
     
     
     
      
    if(meshTest)
    {
        Info<< "--------------------------------" << endl;
        Info<< "    The utility will be run to TEST the MESH GENERATION" << endl;
        Info<< "--------------------------------" << endl;
    
        scalar iTime = 0.0;  //Test crank angle [deg]
        word enginePhSTL;
        
        word caseName;
        string caseConstantFolder;
        string caseSystemFolder;
        string cmd;       
        
        if (args.optionReadIfPresent("crankAngle", iTime) && args.optionReadIfPresent("enginePhase", enginePhSTL))
        {
            FatalErrorIn(args.executable())
                << "Too many options supplied for meshTest, please specify "
                   "only ONE option between:" << nl << nl
                << "    -crankAngle" << nl 
                << "    -enginePhase"<< nl << nl
                << exit(FatalError);
        }
        else if (args.optionReadIfPresent("crankAngle", iTime))
        {
            //- Read the tested crank angle and round to 1st decimal place

            iTime = roundScalar(iTime,1,debug);
            
            
            //- Identify engine phase for the current crank angle
            
            #include "identifyEnginePhase.H"            
            
            
            //- Get case name and create the folder from "init"
            
            word angle = Foam::name(iTime);
            scalar caseStartTime = iTime;

            #include "getCaseName.H"
            
            
            //- Check if the mesh of the ports needed to be created
            
            word lastPortsMeshName = "portsMeshTest";
            
            if(ports)
            {
                #include "checkCreatePortsMeshTest.H"
            }
            
            //- Define case name
            
            caseName = "meshTestCase"+angle;
            caseConstantFolder = caseName+"/constant";
            caseSystemFolder = caseName+"/system";
            
            
            //- Check if the folder for the mesh test already exist: if not, create dictionaries and STL file
            
            bool caseDirExits = dirExist(caseName);

            if(!caseDirExits)
            {
                Info << "--------------------------------" << endl;
                Info << "    Directory " << caseName << " NOT existing! " << endl;
                Info<< "--------------------------------" << endl;
                Info << "    Creating case " << caseName << endl;
                
                //- Define phase and STL names
                #include "definePhaseSTLNames.H"
                
                //- Copy files and dicts necessary for the desired mesh test
                #include "copyFilesAndDictsForMeshTest.H"
                
                //- Create the engine STL for the test mesh
                #include "createSTLForMeshTest.H"
  
            }
            else
            {
                Info << "    Directory " << caseName << " ALREADY exists! " << endl;
                
                //- Clean from previous snappyHexMesh test
                #include "cleanMeshTest.H"
            }
            
            
            //- Create the test mesh
            
            #include "createMeshTest.H"
            
            //- Merge the mesh with the portsMesh
            
            if(ports)
            {
                #include "mergeMeshTestWithPortsMeshTest.H"
            }
            
            //- Create the test mesh of wedge type
            if(wedgeMesh)
            {
                #include "createWedgeMeshTest.H"              
            }
            
            //- Create the topoSet check
            if(topoSetTest)
            {
                #include "createTopoSetTest.H"              
            }
            
            if(testMeshMotion)
            {
                #include "testMeshMotion.H"
            }
            
            //- Create the baffles for ports coupling
            if(!createBafflesBeforeMeshMotion && createBafflesTest)
            {
                #include "checkCreateBaffles.H"
            }
            
        }
        else if (args.optionReadIfPresent("enginePhase", enginePhSTL))
        {
            if(enginePhSTL == "intake")
            {
                currentPhase = INTAKE;
            }
            else if(enginePhSTL == "overlap")
            {
                currentPhase = OVERLAP;
            }
            else if(enginePhSTL == "noOverlap")
            {
                currentPhase = NO_OVERLAP;
            }
            else if(enginePhSTL == "exhaust")
            {
                currentPhase = EXHAUST;
            }
            else if(enginePhSTL == "compression")
            {
                currentPhase = COMPRESSION;
            }
            else
            {
                FatalErrorIn(args.executable())
                        << "Not recognized engine phase, please specify "
                           "one of the following options:" << nl << nl
                        << "    intake" << nl 
                        << "    overlap" << nl
                        << "    noOverlap" << nl
                        << "    exhaust" << nl
                        << "    compression" << nl << nl
                        << exit(FatalError);
            }
            
            
            //- Activate the injection phase, in case a different mesh should be tested
            //  (e.g.: a mesh with the internal part of the injector)
            if(injectorMeshesTest)
            {
                injPhase = true;
                currPhaseNameWithInjection = word(enginePhaseName[currentPhase])+"Injection";
            }
            else
            {
                currPhaseNameWithInjection = word(enginePhaseName[currentPhase]);
            }
            
            
            //- Detect the max/min crank angles of current engine phase
            if(twoStrokesEngine)
            {
                scalar fTime = iTime; //Dummy init because there is no time
                
                #include "infoEnginePhases.H"
                #include "orderEnginePhases.H"
                #include "orderEnginePhasesTwoStrokes.H"
                #include "detectEnginePhaseRangesTwoStrokes.H"
            }
            else
            {
                scalar fTime = iTime; //Dummy init because there is no time
                
                #include "infoEnginePhases.H"
                #include "orderEnginePhases.H"
                #include "detectEnginePhaseRanges.H"
            }
            
            
            //- Check if the mesh of the ports needed to be created
            
            word lastPortsMeshName = "portsMeshTest";
            
            if(ports)
            {
                #include "checkCreatePortsMeshTest.H"
            }
            
            //- Define case name
            
            caseName = "meshTestCase_"+enginePhSTL;
            caseConstantFolder = caseName+"/constant";
            caseSystemFolder = caseName+"/system";
            
            //- Check if the folder for the mesh test already exist: if not, create dictionaries and STL file
            
            bool caseDirExits = dirExist(caseName);

            if(!caseDirExits)
            {
                Info << "--------------------------------" << endl;
                Info << "    Directory " << caseName << " NOT existing! " << endl;
                Info<< "--------------------------------" << endl;
                Info << "    Creating case " << caseName << endl;
                
                //- Define phase and STL names
                #include "definePhaseSTLNames.H"
                
                //- Copy files and dicts necessary for the desired mesh test
                #include "copyFilesAndDictsForMeshTest.H"
                
                //- Use the standard enginePhase STL to test mesh
                cmd = "cp "+caseConstantFolder+"/triSurface/"+currPhaseSTLName+" "+caseConstantFolder+"/triSurface/geometry.stl";
                systemc(cmd,debug,writeOnlyCommands);     
                                
            }
            else
            {
                Info << "    Directory " << caseName << " ALREADY exists! " << endl;
                
                //- Clean from previous snappyHexMesh test
                #include "cleanMeshTest.H"
            }
            
            
            //- Create the test mesh
            
            #include "createMeshTest.H" 
            
            //- Merge the mesh with the portsMesh
            
            if(ports)
            {
                #include "mergeMeshTestWithPortsMeshTest.H"
            }      
            
            //- Create the test mesh of wedge type
            if(wedgeMesh)
            {
                #include "createWedgeMeshTest.H"              
            }
            
            //- Create the topoSet check
            if(topoSetTest)
            {
                #include "createTopoSetTest.H"                
            }

            if(testMeshMotion)
            {
                #include "testMeshMotion.H"
            }

            //- Create the baffles for ports coupling
            if(!createBafflesBeforeMeshMotion && createBafflesTest)
            {
                #include "checkCreateBaffles.H"
            }
            
        }
        else
        {
            FatalErrorIn(args.executable())
                << "No options supplied for crankAngle value or for enginePhase name, please specify:" << nl << nl
                << "    -crankAngle option" << nl 
                << "    OR" << nl 
                << "    -enginePhase option"<< nl << nl
                << exit(FatalError);
        }
        
        
        
        
    }
    else
    {
    
        #include "readPatchListDict.H"
        
        #include "createBoundariesList.H"
        
        #include "writeCreatePatchDicts.H"
    
    }





    // * * * * * * * * * * * * * * * * * * * * //
/* COMMENTED ---->    
    word ofVersionForSnappyHexMesh(engineControlDict.lookup("OFVersionForSnappyHexMesh"));

    Switch hostFile(engineControlDict.lookupOrDefault("useHostFile",false));

    word hostName("");

    if(hostFile)
    {
        hostName = word(engineControlDict.lookup("hostFileName"));
    }
     
    Switch compressionChangeDict(engineControlDict.lookupOrDefault("compressionChangeDict",false)); 

    // alternative snappy
    //monto: hack to use snappyV16.06 in code written for v2.2.5.
    // Note 1: must use v1606 mpirun as well (openmpi 1.10.2 instead of 1.6.5)
    // Note 2: must compile snappyHexMesh
    //with following options:

    // EXE_LIBS =                                                              \
    //  ...
    //  -Wl,-R$(FOAM_LIBBIN) \
    //  -Wl,-R$(FOAM_LIBBIN)/openmpi-1.10.2 \
    //  -Wl,-R$(MPI_ARCH_PATH)/lib64/ \
    //  -Wl,-R$(WM_THIRD_PARTY_DIR)/platforms/$(WM_OPTIONS)/lib/openmpi-1.10.2/
    // Note: use the MPI version actually linked to OpenFOAM alternative
    // distribution

    const dictionary& snappySubDict =
        engineControlDict.subDict("snappyHexMesh");

    const fileName mpiPrefix = snappySubDict.lookup("mpiPrefix");
    const fileName snappyPrefix = snappySubDict.lookup("snappyPrefix");
//    const string mpiExec = mpiPrefix+ "/bin/mpirun";
//    const string snappyExec = snappyPrefix + "/bin/snappyHexMesh";
*/ // COMMENTED <---   
/*
    string snappyExec = "";

    snappyExec = "foamExec -version " + ofVersionForSnappyHexMesh;

    if(np > 1)
    {
        snappyExec += " mpirun -np " + Foam::name(np) + " ";
    }

    snappyExec += "snappyHexMesh";
*/

    // END alternative snappy

/* COMMENTED ---->
    if(IVO>EVC)
    {
        Info << "Engine cycle without overlap phase" << endl;
    }

    Switch meshBlayerInsertion =
        engineControlDict.lookup("meshBlayerInsertion");

    const fileName tempFileUniform("moveOutput.txt");
    //IFstream tempTimeUniform(tempFileUniform);
    const fileName tempFileInversePD("moveOutput_inversePD.txt");
    //IFstream tempTimeInversePD(tempFileInversePD);

    word initialCase = engineControlDict.lookup("initialCase");

    Switch parallelRun = engineControlDict.lookup("parallelRun");
    label np = 0;

    if(parallelRun)
    {
        np = readScalar(engineControlDict.lookup("numberOfSubDomains"));
    }

    Switch createMeshByScript =
        engineControlDict.lookupOrDefault("createMeshByScript", false);


    for (label iCycle = 0; iCycle < engineCycles.nCycles(); iCycle++)
    {

        scalar iTime = engineCycles.multiCycleStartTime();
        scalar iCase = 0;
        scalar iTime_old = iTime;

        while (iTime < engineCycles.multiCycleEndTime())
        {

            scalar caseStartTime = iTime + iCycle*720;
            word angle = Foam::name(iTime + iCycle*720);

            if(caseStartTime >= engineCycles.multiCycleStartTime())
            {
                // identifies current engine phase
                if(twoStrokesEngine)
                {
                     #include "getEnginePhaseTwoStrokes.H"
                }
                else
                {
                    #include "getEnginePhase.H"
                }

                word angleTime = angle;

                #include "getCaseName.H"

                string cmd = "cp -r " + initialCase + " case"+angle;

                Info << "Creating case " << "case" << angle << endl;
                Info << "cmd = " << cmd << endl;
                systemc(cmd,debug,writeOnlyCommands);

                // create stl with createEngineSTL
                #include "createStl.H"

                // create mesh with snappyHexMesh
                #include "createMesh.H"

                // movement is performed first with uniform diffusivity scheme
                cmd = "cp case"+angle+"/constant/dynamicDict/dynamicMeshDict_uniform_"
                    + word(enginePhaseName[currentPhase]);

                cmd += " case"+angle+"/constant/dynamicMeshDict";
                Info << "cmd = " << cmd << endl;
                system(cmd);

                word method = "uniform";


                // move mesh with moveEngineDynamicMesh
                if(twoStrokesEngine)
                {
                    #include "moveMeshTwoStrokesEngine.H"
                }
                else
                {
                    #include "moveMesh.H"
                }

                // read startTimes from the output of moveMesh
                IFstream tempTimeUniform(tempFileUniform);
                scalar temp_uniform;
                tempTimeUniform.read(temp_uniform);
                cmd = "cp moveOutput.txt moveOutput_uniform.txt";
                Info << "cmd = " << cmd << endl;
                system(cmd);

                Info << "temp_uniform = " << temp_uniform<< endl;

                // movement is performed also with inversePD diffusivity scheme
                cmd = "cp case"+angle+"/constant/dynamicDict/dynamicMeshDict_inversePD_"
                    +  word(enginePhaseName[currentPhase]);

                cmd += " case"+angle+"/constant/dynamicMeshDict";
                Info << "cmd = " << cmd << endl;
                system(cmd);

                method = "inversePD";

                if(twoStrokesEngine)
                {
                    #include "moveMeshTwoStrokesEngine.H"
                }
                else
                {
                    #include "moveMesh.H"
                }

                cmd = "cp moveOutput.txt moveOutput_inversePD.txt";
                Info << "cmd = " << cmd << endl;
                system(cmd);

                IFstream tempTimeInversePD(tempFileInversePD);
                scalar temp_inversePD;
                tempTimeInversePD.read(temp_inversePD);

                
                    //IFstream tempTime(tempFileName);
                    //scalar temp2;
                    //tempTime.read(temp2);
                    //scalar temp_inversePD = temp2;
                
                Info << "temp_uniform = " << temp_uniform << endl;
                Info << "temp_inversePD = " << temp_inversePD << endl;

                if(temp_uniform >= temp_inversePD)
                {
                    cmd = "cp case"+angle+"/constant/dynamicDict/dynamicMeshDict_uniform_"
                        +  word(enginePhaseName[currentPhase]);

                    cmd += " case"+angle+"/constant/dynamicMeshDict";
                    Info << "cmd = " << cmd << endl;
                    system(cmd);

                    cmd = "cp moveOutput_uniform.txt moveOutput.txt";
                    Info << "cmd = " << cmd << endl;
                    system(cmd);

                    iTime = temp_uniform;
                }
                else
                {
                    iTime = temp_inversePD;
                }

                if(iTime == iTime_old)
                {
                    iTime = iTime_old + engineCycles.multiCycleDeltaT()[0];
                }

                word angle = Foam::name(iTime + iCycle*720);
                iTime_old = iTime;

                #include "writeMultiDict.H"

                iCase = iCase+1;
                Info << "iTime = " << iTime << endl;
                Info << "iCase = " << iCase << endl;

            }
        }
    }
*/// COMMENTED <--
    Info<< "Case successfully executed in "
        << engineCycles.elapsedCpuTime() << " s"
        << ", clock time = " << engineCycles.elapsedClockTime()
        << " s" << nl << endl;

    Info<< "End\n" << endl;

    return(0);

}


// ************************************************************************* //
