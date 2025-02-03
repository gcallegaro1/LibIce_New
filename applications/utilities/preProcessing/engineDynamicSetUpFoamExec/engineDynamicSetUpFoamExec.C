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
    engineDynamicSetup

Description

\*---------------------------------------------------------------------------*/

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

static bool mustGoOn = false;
static fileName progressFile = "progress.txt";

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
        Info << "cmd = " << command;
    }
    
    if(writeOnly)
    {
        return 1;
    }

    int res = -1;

/*// REMOVED progress.txt file
    ofstream progress;
    if (exists(progressFile))
    {
        ifstream alreadyDone;
        alreadyDone.open(progressFile.c_str(),std::fstream::in);

        char curLine[1024];

        while (!alreadyDone.eof())
        {
            alreadyDone.getline(curLine,1024);

            if (string(curLine).match(command))
            {
                Info<< "  --- SKIP --- " << endl;

                alreadyDone.close();
                return 0;
            }
        }

        alreadyDone.close();
    }
    Info << endl;

    progress.open(progressFile.c_str(),std::fstream::app);
*/

    res = system(command);

/*// REMOVED progress.txt file
    if (res > 0 && !(mustGoOn))
    {
        progress.close();
        FatalErrorIn("engineDynamicsSetUp.C")
        << "systemc(const std::string& command)" << endl
            << " Last command exited with code: " << res << endl
            << exit(FatalError);
    }

    progress << command;
    progress << "\n";

    progress.close();
*/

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

    mustGoOn = true;
    systemc(cmd);
    mustGoOn = false;
      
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
    #include "setRootCase.H"
    #include "createFullCyclesTime.H"

    bool        exPhase(false);
    bool        inPhase(false);
    bool        overPhase(false);
    bool        compPhase(false);
    bool        noOverPhase(false);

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

    // * * Generic ports * * //
    
    Switch ports = false;       //- Are generic ports present? (for now NOT "intake" ones of 2-stroke engines)
    #include "activatePorts.H"  //  -> Detected in "activatePorts.H" providing inside engineControlDict the "portsActivePhases" engine phase list      
    
    // * * * * //
    
    Switch twoStrokesEngine(engineControlDict.lookupOrDefault("twoStrokesEngine",false));
    
    Switch wedgeMesh(engineControlDict.lookupOrDefault("wedgeMesh",false)); //- Do you want a wedge mesh during the "compression" phase? 
    
    Switch intakePorts(engineCycles.engineDict().lookupOrDefault("intakePorts",false)); //- Are intakePorts present?
    
    Switch createBafflesBeforeMeshMotion(engineControlDict.lookupOrDefault("createBafflesBeforeMeshMotion",false)); //- If intakePorts = true, do you want to create baffles before test mesh motion?
    
    Switch calcValvesOpenClose(engineControlDict.lookupOrDefault("calcValvesOpenClose",false)); //REMOVE ASAP!!
    
    // * * Injection process * * //
    
    #include "readInjectorFeatures.H"
    
    // * * * * //
    
    if(calcValvesOpenClose)
    {
        #include "calcValvesOpenClose.H"                //Calculate EVO,EVC,IVO,IVC from valvesLift laws //NEW
        #include "updateDictsWithCalcValvesOpenClose.H" //Write EVO,EVC,IVO,IVC on engineControlDict //NEW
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
            #include "updateDictsWithCalcInjectionStartEnd.H" //Write SOI and EOI on engineControlDict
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
    
    word ofVersionForSnappyHexMesh(engineControlDict.lookup("OFVersionForSnappyHexMesh"));
    string ofPrefixForSnappyHexMesh(engineControlDict.lookupOrDefault<string>("OFPrefixForSnappyHexMesh", "none"));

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


    if(IVO>EVC)
    {
        Info << "Engine cycle without overlap phase" << endl;
    }

    Switch meshBlayerInsertion =
        engineControlDict.lookup("meshBlayerInsertion");

    word initialCase = engineControlDict.lookup("initialCase");

    Switch parallelRun = engineControlDict.lookup("parallelRun");
    label np = 0;

    if(parallelRun)
    {
        np = readScalar(engineControlDict.lookup("numberOfSubDomains"));
    }

    Switch createMeshByScript =
        engineControlDict.lookupOrDefault("createMeshByScript", false);

    
    Switch testUniformDiff(engineControlDict.lookupOrDefault("testUniformDiff", true));
    Switch testInversePDDiff(engineControlDict.lookupOrDefault("testInversePDDiff", true));
    
    if(!testUniformDiff && !testInversePDDiff)
    {
        FatalErrorIn("At least uniform or inversePD diffusivity must be tested for mesh motion") << abort(FatalError);
    }
    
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
                     
                    //- Detect the max/min crank angles of current engine phase
                    #include "detectEnginePhaseRangesTwoStrokes.H"
                    
                    if(gasInjection)
                    {
                        //- Detect if injection is active
                        #include "detectInjectionPhaseTwoStrokes.H"
                        
                        if(injectorMeshes)
                        {
                            //- Update the max/min crank angles of current engine phase considering injection
                            #include "enginePhaseRangesWithInjectionTwoStrokes.H"
                        }
                    }
                }
                else
                {
                    #include "getEnginePhase.H"
                    
                    //- Detect the max/min crank angles of current engine phase
                    #include "detectEnginePhaseRanges.H"
                    
                    if(gasInjection)
                    {
                        //- Detect if injection is active
                        #include "detectInjectionPhase.H"
                        
                        if(injectorMeshes)
                        {
                            //- Update the max/min crank angles of current engine phase considering injection
                            #include "enginePhaseRangesWithInjection.H"
                        }
                    }
                }
                
                word angleTime = angle;

                #include "getCaseName.H"
                
                // * * Check if the mesh of the ports need to be created
                
                word lastPortsMeshName = "portsMesh"; 
                
                if(ports)
                {
                    #include "checkCreatePortsMesh.H"
                }
                
                // * * * * //

                string cmd = "cp -r " + initialCase + " case"+angle;

                Info << "Creating case " << "case" << angle << endl;
                Info << "cmd = " << cmd << endl;
                systemc(cmd);

                // create stl with createEngineSTL
                #include "createStl.H"
                
                // create mesh with snappyHexMesh
                #include "createMesh.H"
                scalar uniformDuration = 0;
                scalar inversePDDuration = 0;
                
                if(testUniformDiff)
                {
                    // movement is performed first with uniform diffusivity scheme
                    cmd = "cp case"+angle+"/constant/dynamicDict/dynamicMeshDict_uniform_"
                        + word(enginePhaseName[currentPhase]);

                    cmd += " case"+angle+"/constant/dynamicMeshDict";
                    Info << "cmd = " << cmd << endl;
                    system(cmd);

                    cmd = "makeEngineMesh -case case"+angle;
                    Info << "cmd = " << cmd << endl;
                    systemc(cmd);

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
                    IFstream lastValidMeshTime("moveOutput.txt");
                    scalar lastTimeMesh;
                    lastValidMeshTime.read(lastTimeMesh);
                    cmd = "cp moveOutput.txt moveOutput_uniform.txt";
                    Info << "cmd = " << cmd << endl;
                    system(cmd);

                    //Info << "temp_uniform = " << lastTimeMesh << endl;
                    uniformDuration = lastTimeMesh;
                }
                
                if(testInversePDDiff)
                {                
                    // movement is performed also with inversePD diffusivity scheme
                    cmd = "cp case"+angle+"/constant/dynamicDict/dynamicMeshDict_inversePD_"
                        +  word(enginePhaseName[currentPhase]);

                    cmd += " case"+angle+"/constant/dynamicMeshDict";
                    Info << "cmd = " << cmd << endl;
                    system(cmd);

                    cmd = "makeEngineMesh -case case"+angle;
                    Info << "cmd = " << cmd << endl;
                    systemc(cmd);

                    word method = "inversePD";

                    if(twoStrokesEngine)
                    {
                        #include "moveMeshTwoStrokesEngine.H"
                    }
                    else
                    {
                        #include "moveMesh.H"
                    }
                    
                    // read startTimes from the output of moveMesh
                    IFstream lastValidMeshTime("moveOutput.txt");
                    scalar lastTimeMesh;
                    lastValidMeshTime.read(lastTimeMesh);
                    cmd = "cp moveOutput.txt moveOutput_inversePD.txt";
                    Info << "cmd = " << cmd << endl;
                    system(cmd);

                    //Info << "temp_inversePD = " << lastTimeMesh << endl;
                    inversePDDuration = lastTimeMesh;
                }

                Info << "temp_uniform = " << uniformDuration << endl;
                Info << "temp_inversePD = " << inversePDDuration << endl;
                
                if(uniformDuration >= inversePDDuration)
                {
                    cmd = "cp case"+angle+"/constant/dynamicDict/dynamicMeshDict_uniform_"
                        +  word(enginePhaseName[currentPhase]);

                    cmd += " case"+angle+"/constant/dynamicMeshDict";
                    Info << "cmd = " << cmd << endl;
                    system(cmd);

                    cmd = "cp moveOutput_uniform.txt moveOutput.txt";
                    Info << "cmd = " << cmd << endl;
                    system(cmd);

                    iTime = uniformDuration;
                }
                else
                {
                    cmd = "cp case"+angle+"/constant/dynamicDict/dynamicMeshDict_inversePD_"
                        +  word(enginePhaseName[currentPhase]);

                    cmd += " case"+angle+"/constant/dynamicMeshDict";
                    Info << "cmd = " << cmd << endl;
                    system(cmd);

                    cmd = "cp moveOutput_inversePD.txt moveOutput.txt";
                    Info << "cmd = " << cmd << endl;
                    system(cmd);
                    
                    iTime = inversePDDuration;
                }

                if(iTime == iTime_old)
                {
                    //iTime = iTime_old + engineCycles.multiCycleDeltaT()[0];  //OLD wrong version because forces a time increase despite the mesh movement was failed
                    FatalErrorIn("engineDynamicSetUpFoamExec.C")
                        << "FAILURE in the MESH MOVEMENT with both 'uniform' and 'inversePD' approaches." << nl
                        << "    Mesh generated at Crank Angle = " << iTime_old << nl
                        << "    is valid only until Crank Angle = " << iTime << nl << nl
                        << "    --> IMPROVE MESH at Crank Angle = " << iTime_old << nl << nl
                        << exit(FatalError);
                }
                
                if(!createBafflesBeforeMeshMotion)
                {                
                    if(intakePorts)
                    {
                        //Create baffles only during intake and overlap, because intakePorts only are present
                        if((currentPhase == INTAKE) || (currentPhase == OVERLAP))
                        {
                            #include "createBafflesAfter.H"
                        }          
                    }
                    else if(ports)
                    {               
                        //Create baffles only during user-defined phases
                        bool activePort = false;
                        word currPhaseName = word(enginePhaseName[currentPhase]);
                        
                        forAll(portsActivePhases, phaseI)
                        {
                            word userDefPhase = portsActivePhases[phaseI];
                            if(userDefPhase == currPhaseName)
                            {
                                activePort = true;
                                Info << "--> Ports are ACTIVE during " << userDefPhase << endl;
                                break;
                            }
                        }
                        
                        if(activePort)
                        {
                            #include "createBafflesAfter.H"
                        }  
                        else
                        {
                            Info << "--> Ports are NOT ACTIVE during " << currPhaseName << endl;
                        }    
                    }
                    else
                    {
                        // Do nothing
                    }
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

    Info<< "Case successfully executed in "
        << engineCycles.elapsedCpuTime() << " s"
        << ", clock time = " << engineCycles.elapsedClockTime()
        << " s" << nl << endl;

    Info<< "End\n" << endl;

    return(0);

}


// ************************************************************************* //
