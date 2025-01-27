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

    engineDynamicMesh

Description

    Utility for the automatic generation of dynamic meshes to simulate
    full cycles of reciprocating engines with crank-connectingRod mechanisms
    (4-stroke and 2-stroke).

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "DynamicList.H"

#include "fvCFD.H"
#include "multiCycleEngineTimeEvo.H"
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


enum dynamicMeshApproach
{
    FvMOTION,
    LAYERING
};

static const NamedEnum<dynamicMeshApproach, 2> dynamicMeshApproachName;

template<>
const char* Foam::NamedEnum<
    dynamicMeshApproach, 2
    >::names[] =
{
    "fvMotionEngineMesh",
    "pistonLayer"
};


#include "usefulFunctions.H"


int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Utility for the automatic generation of dynamic meshes "
        "to simulate full cycles of reciprocating engines with "
        "crank-connectingRod mechanisms (4-stroke and 2-stroke)."
    );
    
    #include "commandLineOptions.H"
    
    #include "setRootCase.H"
    #include "readEngineControlDict.H" 
    #include "defineCommandLineOptions.H"
    
    // * * Define main variables  * * //
    
    word meshDurationFileName = "meshDurationEndTime.txt";
    word meshSubRegionsFileName = "meshSubRegions.txt";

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
    
    dynamicMeshApproach currDynamicMesh;
    
    // * * * * //
    
    if(calcValvesOpenClose)
    {
        //- Calculate EVO,EVC,IVO,IVC from valvesLifts profiles
        #include "calcValvesOpenClose.H"
    }
    else
    {
        EVO = readScalar(engineControlDict.lookup("EVO"));
        EVC = readScalar(engineControlDict.lookup("EVC"));
        IVO = readScalar(engineControlDict.lookup("IVO"));
        IVC = readScalar(engineControlDict.lookup("IVC"));
    }
    
    //- Write EVO,EVC,IVO,IVC on fullCycleInfo file
    #include "updateDictsWithCalcValvesOpenClose.H"
    
    
    //- Rescale engine phases whithin "engineCycles.cycleDuration()" interval
    #include "rescaleEnginePhases.H"
    
    
    //-- Injection process
    
    if(gasInjection)
    {
        if(calcInjectionStartEnd)
        {
            //- Calculate SOI and EOI from injection profile
            #include "calcInjectionStartEnd.H"                
        }
        else
        {
            SOI = readScalar(engineControlDict.lookup("SOI"));
            EOI = readScalar(engineControlDict.lookup("EOI"));
        }
        
        //- Write SOI and EOI on fullCycleInfo file
        #include "updateDictsWithCalcInjectionStartEnd.H"
        
        //- Rescale SOI and EOI whithin "engineCycles.cycleDuration()" interval
        #include "rescaleInjectionStartEnd.H"
    }
    
    // * * * * * Create the engine dynamic mesh * * * * * * //
    
    string cmd;
    
    word globalMeshPrefix = engineCycles.meshPrefixPath();
    #include "checkIfGlobalMeshFolderExists.H"  
    
    scalar iTime = engineCycles.startTime();
    scalar iCase = 0;
    scalar endTimeForMeshGen = engineCycles.endTime();
    word caseName;
    string caseConstantFolder;
    string caseSystemFolder;
    
    scalarList iTimeList;
    label iTimeListLabel = 0;
    
    if(meshTest)
    {
        if (args.optionReadIfPresent("crankAngleList", iTimeList))
        {
            if(iTimeList.size() < 1)
            {
                FatalErrorIn(args.executable())
                << "Empty crankAngleList values! --> Please specify at least 1 value inside the list." << nl << nl
                << exit(FatalError);
            }
            
            forAll(iTimeList, valI)
            {
                //- Read each crank angle the user desires to test, and round to 1st decimal place
                iTimeList[valI] = roundScalar(iTimeList[valI],1,debug);
            }
            
            //- Set iTime with 1st value inside the iTimeList
            iTime = iTimeList[iTimeListLabel];
            
            //- Set endTimeForMeshGen with last value inside the iTimeList
            //  with a slight increase to get it
            scalar tol = 0.001;
            label lastITimeListItem = iTimeList.size() - 1;
            endTimeForMeshGen = iTimeList[lastITimeListItem] + tol;
        }   
        else
        {
            FatalErrorIn(args.executable())
                << "No options supplied for crankAngleList values (because this is a MESH TEST). Please specify:" << nl << nl
                << "    -crankAngleList option" << nl << nl
                << exit(FatalError);
        }
    }

    while (iTime < endTimeForMeshGen)
    {
        word angle = Foam::name(iTime);
        
        //- Read all parameters that can change from different times
        #include "readEngineControlDictTimeI.H" 
        
        //- Define variables varying over different times
        #include "defineVarForTimeI.H"
        
        //- Identify engine phase for the current crank angle            
        #include "identifyEnginePhase.H"
        
        //- Store angle time and update angle according to case name definition
        //  (zeros in front of the value)
        word angleTime = angle;
        #include "getCaseName.H"


        //----------------------------------------------------------------------------
        // * * Check if the mesh of the ports needs to be created                
        word lastPortsMeshName = "portsMesh";
        if(meshTest)
        {
            lastPortsMeshName = "meshTest"+lastPortsMeshName;
        } 
        lastPortsMeshName = globalMeshPrefix+"/"+lastPortsMeshName;
        
        if(ports)
        {
            #include "checkCreatePortsMesh.H"
        }
        
        
        //----------------------------------------------------------------------------
        // * * Create dymanic mesh case and engine STL at current crank-angle
                       
        //- Define case name             
        caseName = "case"+angle;
        if(meshTest)
        {
            caseName = "meshTestCase"+angle;
        }
        caseName = globalMeshPrefix+"/"+caseName;
        caseConstantFolder = caseName+"/constant";
        caseSystemFolder = caseName+"/system";                
        
        //- Do operations if "caseName" folder already exists
        #include "handleAlreadyExistingCase.H"

        Info<< "--------------------------------" << endl;
        Info<< tab << "Creating case " << caseName << endl;
        
        //- Define phase and STL names
        //#include "definePhaseSTLNames.H" //<------- DEPRECATED entry - TO BE REMOVED!!
        
        //- Define phase name
        string currPhaseName = word(enginePhaseName[currentPhase]);
        Info<< "--------------------------------" << endl;
        Info<< tab << "Current phase name: " << currPhaseName << endl;
        
        //- Copy files and dicts necessary for the desired mesh generation
        switch(currDynamicMesh)
        {
            case FvMOTION:
                {
                    #include "copyFilesAndDictsFvMotionEngineMesh.H"
                    break;
                }
            case LAYERING:
                {
                    //TO BE IMPLEMENTED
                    break;
                }
            default:
                FatalErrorIn("engineDynamicMesh.C") << endl
                    << "Not available dynamicMesh approach!" << endl
                    << "Please specify one of the following approaches inside 'constant/engineGeometry' dictionary:" << endl
                    << "    'fvMotionEngineMesh' --> mesh deformation" << endl
                    << "    'pistonLayer' --> layer addition/removal" << endl
                    << exit(FatalError);
        }
        
        //- Create the engine STL
        #include "createSTL.H"


        //----------------------------------------------------------------------------
        // * * Check if the mesh of the closed manifolds (static meshes) need to be created                                
        #include "checkCreateClosedManifoldsMesh.H"                                

        //----------------------------------------------------------------------------
        // * * Create engine dynamic mesh               
        #include "createMesh.H"

        //----------------------------------------------------------------------------
        // * * Test engine dynamic mesh motion (if needed)
                
        if(testMeshMotion)
        {
            switch(currDynamicMesh)
            {
                case FvMOTION:
                    {
                        #include "testFvMotionEngineMesh.H"
                        break;
                    }
                case LAYERING:
                    {
                        //TO BE IMPLEMENTED
                        break;
                    }
                default:
                    FatalErrorIn("engineDynamicMesh.C") << endl
                        << "Not available dynamicMesh approach!" << endl
                        << "Please specify one of the following approaches inside 'constant/engineGeometry' dictionary:" << endl
                        << "    'fvMotionEngineMesh' --> mesh deformation" << endl
                        << "    'pistonLayer' --> layer addition/removal" << endl
                        << exit(FatalError);
            }
        }

        if(validMeshDuration)
        {                
            //- Create the baffles for ports coupling after mesh deformation
            if(!createBafflesBeforeMeshMotion && createBafflesTest)
            {
                #include "checkCreateBaffles.H"
            }
        }
        else
        {
            if(goBackInTimeIfInvalidMesh)
            {
                #include "findBackTimeForMeshGen.H"
            }
            else
            {
                FatalErrorIn("engineDynamicMesh.C")
                            << "Invalid mesh duration with disabled possibility to try to generate a mesh back-in-time (flag 'goBackInTimeIfInvalidMesh')." << nl 
                            << "    --> Suggested to IMPROVE MESH DICTIONARIES and RE-CREATE the MESH at Crank Angle = " << iTime << " [CAD]" << nl << nl
                            << exit(FatalError);  
            }
        }
        
        
        // OLD CODE ----> Choose what to keep!!!

        iCase = iCase+1;
        Info << "iTime = " << iTime << endl;
        Info << "iCase = " << iCase << endl;
        
        if(meshTest)
        {
            iTimeListLabel++;
            
            if(iTimeListLabel < iTimeList.size())
            {
                //- Set iTime with next value inside the iTimeList
                //  if iTimeListLabel is still inside the list.
                iTime = iTimeList[iTimeListLabel];
            }
            else
            {
                break;
            }
        }
    }


    if(meshTest)
    {
        Info << "Mesh test successfully executed in ";
    }
    else
    {
        Info << "Mesh generation successfully executed in ";
    }
    
    Info << engineCycles.elapsedCpuTime() << " s"
         << ", clock time = " << engineCycles.elapsedClockTime()
         << " s" << nl << endl;

    Info<< "End\n" << endl;

    return(0);

}


// ************************************************************************* //
