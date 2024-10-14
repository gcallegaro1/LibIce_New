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

    runFullCycleCase

Description

    Utility for handling multi-cycles simulations of reciprocating engines
    over multiple dynamic/static meshes.
    
    For engines with crank-connectingRod mechanisms (4-stroke and 2-stroke).

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "multiCycleEngineTimeEvo.H"
#include "IFstream.H"
#include "OFstream.H"

#include "graph.H" //<------ CHECK!! in options

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//---> VERIFICARE che l'ultimo elemento di engineCycles.meshNamesTargetMap()[iMesh] sia una lista di mesh a inizio ciclo
//---> Fare in modo che:
//      2) Prevedere opzione da terminale tipo "-mapFields" che consenta di effettuare il mapFields
//         dal caso / dai casi precedente/i. Per fare ciò è sufficiente raccogliere le informazioni dai
//         casi precedenti per ogni tipologia di mesh.

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Utility for handling multi-cycles simulations of "
        "reciprocating engines over multiple dynamic/static meshes. "
        "For engines with crank-connectingRod mechanisms "
        "(4-stroke and 2-stroke)."
    );
    
    #include "commandLineOptions.H"
    
    #include "setRootCase.H"
    #include "readEngineControlDict.H" 
    #include "defineCommandLineOptions.H"

    //- Loop over total cycles to simulate
    for(label iCycle = engineCycles.nCycleStartTime(); iCycle <= engineCycles.nCycleEndTime(); iCycle++)
    {
        scalar iCycleStartElapsedCpuTime = engineCycles.elapsedCpuTime();
        scalar iCycleStartElapsedClockTime = engineCycles.elapsedClockTime();

        //- Loop over total meshes covering the cycle to simulate (enter at least the once)
        label iMesh = 0;
        
        do
        {
            //- Update all features of current iCycle at the beginning of each
            //  iMesh, in order to account for user-modifications during the simulation
            //  runTime.
            #include "readEngineControlDictCycleI.H" 
            
            if(!skipToNextMesh)
            {
                //- Init case times and paths            
                scalar caseStartTime = engineCycles.startTimes()[iMesh];
                scalar caseEndTime = engineCycles.endTimes()[iMesh];
                
                word caseNamePrefix = engineCycles.meshNamesPrefix()[iMesh];
                word caseName = engineCycles.meshNames()[iMesh];
                
                word globalMeshPrefix = engineCycles.curCyclePrefixPath();           
                caseName = globalMeshPrefix+"/"+caseName;
                string caseConstantFolder = caseName+"/constant";
                string caseSystemFolder = caseName+"/system";
                
                bool isLastCase = false;
                
                //- Check if this is the last case
                #include "checkIsLastCaseToRun.H"
                
                if(!isFirstCaseMapOnly)
                {
                    if(!isFirstCaseWithTimeInsideMesh)
                    {
                        //- Copy a clean cellMotionU field
                        //  from the init/0 folder
                        #include "copyCellMotionU.H"
                            
                        //- Check if running setFields
                        #include "checkRunSetFields.H"
                        
                        //- Check if running setPressureLaplacian
                        #include "checkRunSetPressureLaplacian.H"
                    }
                                
                    //- Get the current solver name
                    word solverName = engineControlDict.lookup("solverName");
                    
                    //- Do fields initialization for combustion,
                    //  if this is combustion solver start-time.
                    if(combustionSolverOn[iMesh])
                    {                   
                        solverName = combustionSolverName;
                        
                        if
                        (
                            combustionSolverWasOff[iMesh]
                            &&
                            !isFirstCaseWithTimeInsideMesh
                        )
                        {
                            //-- Do only when the combustion solver was not already active                       
                            #include "createTuField.H"
                            #include "initFieldsForCombustion.H"
                        }
                    }
                    
                    
                    //- Decompose case for parallel computation
                    if(parallelRun)
                    {
                        if
                        (
                            (!isFirstCaseWithTimeInsideMesh)
                            ||
                            forceFirstDecomposition
                        )
                        {
                            #include "runDecomposeUtility.H"
                        }
                    }
                    
                    //- Run the solver
                    #include "runDetectedSolver.H"
                    
                    //- Reconstruct the case, if parallel computation
                    if(parallelRun)
                    {
                        #include "runReconstructUtility.H"
                    }
                }
                
                if(!isLastCase)
                {
                    //- Map the fields to the next mesh
                    //  and do all related operations
                    #include "runFieldsMapper.H"
                }
                
                //- Clean case from processors folders
                if(parallelRun)
                {
                    if(!isFirstCaseMapOnly)
                    {
                        #include "removeProcessorsFolders.H"
                    }
                }
            }
            
            iMesh++;
            
        }while(iMesh < engineCycles.nMeshes());
        
        scalar iCycleElapsedCpuTime = engineCycles.elapsedCpuTime() - iCycleStartElapsedCpuTime;
        scalar iCycleElapsedClockTime = engineCycles.elapsedClockTime()- iCycleStartElapsedClockTime;
        
        //- Print simulation duration of cycleI
        Info<< "--> Completed simulation of cycle n." << iCycle << " in"
            << "  ExecutionTime = "
            << iCycleElapsedCpuTime << " s"
            << "  ClockTime = "
            << iCycleElapsedClockTime << " s"
            << nl << endl;
    }
    
    Info<< "Full-cycle simulation successfully executed in"
        << "  ExecutionTime = "
        << engineCycles.elapsedCpuTime() << " s"
        << "  ClockTime = "
        << engineCycles.elapsedClockTime() << " s"
        << nl << endl;

    Info<< "End\n" << endl;
    
    return(0);


//---> OLD CODE    
                
// 0.1) check if last case to run ---> DONE

// 0.2) copy cellMotionU ---> DONE

// 1) setFields ---> DONE

// 2) setPressureLaplacian ---> DONE

// 3) get solver name and check if setTabFF for combustion start to DO --> DONE

// 4) decomposePar ---> DONE

// 5) run the solver ---> DONE

// 6) reconstructPar ---> DONE

// 7) mapFields (only if it is not last case)  ---> DONE --> check if last value of wordList engineCycles.meshNamesTargetMap()[iMesh] is the 1st mesh of the cycle!

// 8) copy uniform folder in case of mapping from combustion to combustion case

// 9) clean processors folders

}


// ************************************************************************* //
