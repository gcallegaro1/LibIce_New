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

    createPostProcFullCycleCase

Description

    Utility for creating "cycle_X_postProc" folders to allow the post-processing of
    each cycle of a full-cycle simulation of reciprocating engines over multiple 
    dynamic/static meshes.
    
    Inside a "cycle_X_postProc" directory, all simulated cases will be merged together, 
    on the basis of:
    -) their mesh type (e.g.: "case", "closedExhaust" and "closedIntake");
    -) their mesh deformation technique (e.g.: "fvMotion" or "layering")
    -) their mesh duration (e.g.: if two "closedIntake" meshes are not consecutive
                                  they will be handled separately)
    
    For engines with crank-connectingRod mechanisms (4-stroke and 2-stroke).

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "multiCycleEngineTimeEvo.H"
#include "IFstream.H"
#include "OFstream.H"

#include "graph.H" //<------ CHECK!! in options

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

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


int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Utility for creating 'cycle_X_postProc' folders "
        "to allow the post-processing of each cycle of "
        "a full-cycle simulation of reciprocating engines "
        "over multiple dynamic/static meshes. "
        "For engines with crank-connectingRod mechanisms "
        "(4-stroke and 2-stroke)."
    );
    
    #include "commandLineOptions.H"
    
    #include "setRootCase.H"
    #include "readEngineControlDict.H"
    #include "defineCommandLineOptions.H"
    
    //- Variable for handling different dynamic mesh types
    dynamicMeshApproach currDynamicMesh;
    
    
    label iCycle = iCycleStart;

    //- Loop over all cycles to post-process
    while(iCycle <= iCycleEnd)
    {
        //- Set post-processing features of current cycle
        //  (start/end times lists)  

        engineCycles.setCurrCyclePostProcessingFeatures
        (
            iCycleStartTime,
            iCycleEndTime,
            iCycle,
            true,
            writeOnlyCommands,
            debug
        ); 
        
        //- Variable for syncronizing files/folders of non-mesh-type
        //  only 1 time for each cycle to post-process.
        bool syncrNonMeshTypes = true;
            
        //- Loop over total meshes covering the cycle to simulate (enter at least the once)
        label iMesh = 0;
        
        while(iMesh < engineCycles.nMeshes())
        {
            //Cose da fare:
            //  1) Definire limiti validità mesh (start-end times), prefisso e nome ---> FATTO!
            //
            //  2) Se prefisso "case", leggere la tipologia di deformazione e inizializzare la variabile "currDynamicMesh" ---> FATTO!
            //
            //  3) Definire cartella target in cui inserire questa mesh 
            //      (es: a) cycle_0_postProc -> esiste? Se no, creare!) ---> FATTO!
            //      (    b) cycle_0_postProc/case -> esiste? Se no, creare! -> cycle_0_postProc/case_caseStartTime_caseEndTime)
            //      (    c) cycle_0_postProc/case -> esiste? Si -> leggi "caseStartTime" e "caseEndTime" 
            //  -> verificare:
            //         1) meshStart < caseStartTime
            //              --> Se meshEnd >= caseStartTime -> questa mesh va unita a quella letta
            //                      -> Se meshEnd > caseEndTime --> rinomino cartella in "case_meshStart_meshEnd"
            //                      -> Se meshEnd <= caseEndTime --> rinomino cartella in "case_meshStart_caseEndTime"
            //              --> Se meshEnd < caseStartTime -> questa mesh è separata da quella letta --> verificare non ci siano altre cartelle "case"
            //                          prima di creare la nuova cartella "case_meshStart_meshEnd" (caso separato perchè non in continuità).
            //            
            //         2) meshStart >= caseStartTime
            //              --> Se meshStart > caseEndTime -> questa mesh è separata da quella letta --> verificare non ci siano altre cartelle "case"
            //                          prima di creare la nuova cartella "case_meshStart_meshEnd" (caso separato perchè non in continuità).
            //              --> Se meshStart <= caseEndTime -> questa mesh va unita a quella letta
            //                      -> Se meshEnd > caseEndTime --> rinomino cartella in "case_caseStartTime_meshEnd"
            //                      -> Se meshEnd <= caseEndTime --> ok

            
            //- Init mesh times and paths
            scalar meshStartTime = engineCycles.startTimes()[iMesh];
            scalar meshEndTime = engineCycles.endTimes()[iMesh];
            
            word meshStartTimeName = Foam::name(meshStartTime);
            word meshEndTimeName = Foam::name(meshEndTime);
            
            word meshNamePrefix = engineCycles.meshNamesPrefix()[iMesh];
            word meshName = engineCycles.meshNames()[iMesh];
            
            word globalMeshPrefix = engineCycles.curCyclePrefixPath();
            meshName = globalMeshPrefix+"/"+meshName;
            string meshConstantFolder = meshName+"/constant";
            string meshSystemFolder = meshName+"/system";
            
            
            Info<< tab << "START the post-processing generation for the '" 
                << meshName << "' source mesh case." << nl << endl;
                
                
            //- Read which dynamic mesh deformation is used and update "currDynamicMesh" value
            if(meshNamePrefix == "case")
            {
                #include "readDynMeshApproachMeshI.H"
            }
            
            
            //- Define target folder to allocate current mesh results
            word targetCaseStartTimeName;
            word targetCaseEndTimeName;
            
            word targetCaseName;
            string targetCaseConstantFolder;
            string targetCaseSystemFolder;
            
            #include "defineTargetCaseForMeshI.H"


            //- Create links from source cycle folder to target post-processing folder
            // for all detected files that are NOT included inside mesh-types folders 
            // Do it only once per cycle!
            if(syncrNonMeshTypes)
            {
                #include "createLinksToOtherFilesAndFoldersInCycle.H"    
                syncrNonMeshTypes = false;
            }
            
            
            //- Create all current mesh time-folders inside target case
            #include "createPostProcInsideEachTimeFolder.H"
            
            
            //- Syncronize "constant" and "system" folders inside target case
            //  with "init" and "system" folders.
            #include "syncrConstAndSystFolders.H" //SONO QUI! <---
            
            
            //NOTA:
            // 1) creare/sincronizzare cartelle "constant" e "system" nella cartella "targetCaseName" con lo stretto indispensabile
            
            
            
            //NOTA:
            // Dopo aver generato il caso di post-processing per Paraview, iterando su tutte le mesh e allocandole
            // ai casi target, generare i file di post-process nel seguente modo:
            // 1) iterare su ogni tipologia di caso target (es: case, case_pistonLayer, closedExhaust e closedIntake)
            // 2) per ogni tipologia target, estrarre start/end times e iterare su tutte le mesh comprese tra i 2 tempi
            // 3) ricostruire iterativamente tutti i file di output, iterando ricorsivamente all'interno di tutte le cartelle
            //      che non sono "constant", "system" o tempi scritti.
            
            Info<< tab << "--------------------------------" << endl;
            Info<< tab << "COMPLETED the post-processing generation for the '" 
                << meshName << "' source mesh case." << nl << endl;
            Info<< "--------------------------------" << endl;          
            
            
            iMesh++;
            
        }
         
        if(imposedCycleList)
        {
            iCycleListLabel++;
            
            if(iCycleListLabel < iCycleList.size())
            {
                //- Set iCycle with next value inside the iCycleList
                //  if iCycleListLabel is still inside the list.
                iCycle = iCycleList[iCycleListLabel];
            }
            else
            {
                //- Increased iCycle value, to exit from while loop.
                iCycle++;
            }
        }
        else
        {
            iCycle++;
        }
    }
    
    Info<< "Post-processing generation successfully executed in"
        << "  ExecutionTime = "
        << engineCycles.elapsedCpuTime() << " s"
        << "  ClockTime = "
        << engineCycles.elapsedClockTime() << " s"
        << nl << endl;

    Info<< "End\n" << endl;
    
    return(0);

}


// ************************************************************************* //
