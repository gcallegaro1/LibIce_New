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

Class
    multiCycleEngineTimeEvo

Description
    Evolution of the class to handle multi-cycle simulation of 
    four-stroke and two-stroke engines.

SourceFiles
    multiCycleEngineTimeEvo.C

\*---------------------------------------------------------------------------*/

#ifndef multiCycleEngineTimeEvo_H
#define multiCycleEngineTimeEvo_H

#include "IOdictionary.H"
#include "engineTime.H"
#include "crankConRod.H"

#include "scalarField.H"
#include "engineTopoChangerMesh.H"
#include "IFstream.H"
#include "OFstream.H"

#include "mathematicalConstants.H"

#include <fstream>
#include <iomanip>
#include <math.h>
#include <string>
#include <vector>
#include <dirent.h>

#include "graph.H" //<------ CHECK!! in options
#include "interpolateXY.H" //<------ CHECK!! in options

#include <sys/types.h>  //<------ CHECK!! in options
#include <sys/stat.h>   //<------ CHECK!! in options

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{


/*---------------------------------------------------------------------------*\
                           Class multiCycleEngineTimeEvo Declaration
\*---------------------------------------------------------------------------*/

class multiCycleEngineTimeEvo
:
    public crankConRod
{
    // Private data

        // General variables

            //- Cycle duration 
            //  (4-stroke: 720 CAD; 2-stroke: 360 CAD)
            scalar cycleDuration_;
            
            //- Name of "engineControlDict" file
            fileName engineControlDictFileName_;
            
        // Engine cycles operations control
        
            //- N. of engine cycles to be simulated
            //  (e.g.: 4)
            label nTotCycles_;
            
            //- Global start-time of each engine cycle.
            scalar cycleStartTime_;
            
            //- Global end-time of each engine cycle.
            //  Its default value is imposed to:
            //      cycleEndTime_ = cycleStartTime_ + cycleDuration_
            scalar cycleEndTime_;
            
            //- Start-time of the operations to do.
            //  It defines an intermediate start of
            //  operations between:
            //      cycleStartTime_ 
            //          <= 
            //      startTime_
            //          < 
            //      endTime_
            scalar startTime_;
            
            //- End-time of the operations to do.
            //  It defines an intermediate end of
            //  operations between:
            //      startTime_
            //          < 
            //      endTime_
            //          <=
            //      cycleEndTime_
            //  Default value: cycleEndTime_
            scalar endTime_;
            
            //- End-time entry has been read from dictionary.
            bool readEndTime_;
            
            //- N. of engine cycle where the startTime
            //  is positioned.
            //  (e.g. 0)
            label nCycleStartTime_;
            
            //- N. of engine cycle where the endTime
            //  is positioned.
            //  (e.g. 3)
            label nCycleEndTime_;

            
            
        // Control variables for global mesh list (including different mesh types)
        // to define the simulation sequence.

            //- Number of total meshes used in 1 cycle during the simulation
            label nMeshes_;
            
            //- List of mesh names (1 name for each mesh used in 1 cycle)
            DynamicList<word> meshNames_;
            
            //- List of mesh names prefix (1 prefix related to each mesh name used in 1 cycle)
            DynamicList<word> meshNamesPrefix_;
                    
            //- List of start times (1 time for each mesh used in 1 cycle)
            DynamicList<scalar> startTimes_;
            
            //- List of end times (1 time for each mesh used in 1 cycle)
            DynamicList<scalar> endTimes_;
            
            //- List of list of mesh names (1 list of names for each "source" mesh used in 1 cycle)
            //  to which the mesh inside "meshNames" list needs to map its final results.
            //  Each sub-list will be:
            //  -) of 1 element only, in case the source mesh will map to a single target
            //  -) > 1 elements, in case the source mesh will map to multiple targets
            //  Last element will be:
            //  -) the start time of the engine cycle, if all cycle is simulated (to go to next engine cycle)
            //  -) the start time of the following mesh, also in case the simulation stops before the end of
            //     the engine cycle.
            DynamicList< DynamicList<word> > meshNamesTargetMap_;
            
            //- List of bool values (1 for each mesh used in 1 cycle)
            //  identifying wich meshes will map to a subset mesh target
            DynamicList<bool> meshNamesToMapToSubset_;
            
            //- List of target mesh subset names (1 list for each mesh target)
            //  to which results need to be mapped (read only when the corresponding 
            //  meshNamesToMapToSubset_ value is true).
            //  A list of subset will be initialized to those source meshes characterized by
            //  a number of subset > to the number of target mesh subsets.
            DynamicList< DynamicList< DynamicList<word> > > targetSubsetNames_;
            
 
 
            
        // Control variables for each mesh type (dynamic and closed manifolds meshes)
        
            //- List of prefix of allowed mesh types
            wordList meshTypesPrefix_;

            //- List of mesh names for each mesh type 
            //  (1 name for each mesh used in 1 cycle of each mesh type)
            DynamicList< DynamicList<word> > meshNamesMT_;
        
            //- List of start times for each mesh type 
            //  (1 time for each mesh used in 1 cycle of each mesh type)
            DynamicList< DynamicList<scalar> > startTimesMT_;
            
            //- List of end times for each mesh type 
            //  (1 time for each mesh used in 1 cycle of each mesh type)
            DynamicList< DynamicList<scalar> > endTimesMT_;
            
            
            
            // User-defined time-step
            
            //- Activate the control for user-defined time-steps
            //  (1 choice for each mesh used in 1 cycle of each mesh type).
            DynamicList< DynamicList<bool> > multipleTimeStepsMT_; 
            
            //- List of user-defined time-steps 
            //  (1 dynamic list for each mesh used in 1 cycle of each mesh type).
            //  It can be varied run-time, according to the user preferences.
            //  RICORDARSI di aggiornarla ad ogni time-step! <----------------
            DynamicList< DynamicList< DynamicList<scalar> > > timeStepsMT_;
            
            //- List of start-times for the user-defined time-steps
            //  (1 dynamic list for each mesh used in 1 cycle of each mesh type).
            //  It can be varied run-time, according to the user preferences.
            //  RICORDARSI di aggiornarla ad ogni time-step! <----------------
            DynamicList< DynamicList< DynamicList<scalar> > > startTimesForTimeStepsMT_;
            
            //- List of write intervals for the user-defined time-steps
            //  (1 dynamic list for each mesh used in 1 cycle of each mesh type).
            //  It can be varied run-time, according to the user preferences.
            //  RICORDARSI di aggiornarla ad ogni time-step! <----------------
            DynamicList< DynamicList< DynamicList<scalar> > > writeIntervalsForTimeStepsMT_;
            
            
            
            // Variable time-step
            
            //- Activate the control for a variable time-step, 
            //  according to Courant Number
            //  (1 choice for each mesh used in 1 cycle of each mesh type).
            DynamicList< DynamicList<bool> > adjustTimeStepMT_; 
            
            //- List of maximum Courant Numbers to calculate the time-step
            //  (1 value for each mesh used in 1 cycle of each mesh type).
            //  It can be varied run-time, according to the user preferences.
            //  RICORDARSI di aggiornarla ad ogni time-step! <----------------
            DynamicList< DynamicList<scalar> > maxCoMT_;
            
            //- List of maximum allowed time-step
            //  (1 value for each mesh used in 1 cycle of each mesh type).
            //  It can be varied run-time, according to the user preferences.
            //  RICORDARSI di aggiornarla ad ogni time-step! <----------------
            DynamicList< DynamicList<scalar> > maxDeltaTMT_;
            
            //- List of maximum allowed distance (only for CHT simulations)
            //  (1 value for each mesh used in 1 cycle of each mesh type).
            //  It can be varied run-time, according to the user preferences.
            //  RICORDARSI di aggiornarla ad ogni time-step! <----------------
            DynamicList< DynamicList<scalar> > maxDiMT_;
            
            //- List of write intervals for the variable time-step
            //  (1 value for each mesh used in 1 cycle of each mesh type).
            DynamicList< DynamicList<scalar> > writeIntervalForAdjustMT_;
            
            
            
            // Times to write control
            
            //- Activate the control for times to write
            //  (1 choice for each mesh used in 1 cycle of each mesh type).
            DynamicList< DynamicList<bool> > timeStepListMT_;
            
            //- List of user-defined times to write, calculated from 'writeIntervalsMTDictRead_'.
            //  (1 dynamic list for each mesh used in 1 cycle of each mesh type).
            //  It can be varied run-time, according to the user preferences.
            //  RICORDARSI di aggiornarla ad ogni time-step! <----------------
            DynamicList< DynamicList< DynamicList<scalar> > > timeStepValuesToWriteMT_;


        // Other variables
        
            // Names of dictionaries
            
                // To read and write
                
                word adjustTimeStepMTDict_;
                word maxCoMTDict_;
                word maxDeltaTMTDict_;
                word maxDiMTDict_;
                
                // To read only
                
                word timeStepsMTDictRead_;
                word writeIntervalsMTDictRead_;
                
                // To write only
            
                word multipleTimeStepsMTDictWrite_;
                word startTimesForTimeStepsMTDictWrite_;
                word timeStepsMTDictWrite_;
                word writeIntervalsForTimeStepsMTDictWrite_;
                
                word timeStepListMTDictWrite_;
                word timeStepValuesToWriteMTDictWrite_;


            // Prefix paths for mesh generation and
            // multi-mesh simulations
            
                //- Prefix for mesh folder
                word meshPrefixPath_;
                
                //- Prefix for cycleI simulation folder
                word cycleIPrefixPath_;
                
                //- Prefix for curCycle simulation folder
                word curCyclePrefixPath_;
                
            
            // Useful variables during multi-mesh simulations
            
                //- Current simulation crank-angle
                scalar curTheta_;
                
                //- N. of engine cycle where the simulation
                //  is located.
                //  It can be in bewteen:
                //      nCycleStartTime_
                //          <=
                //      curCycle_
                //          <=
                //      (nTotCycles_ - 1)
                label curCycle_;


    // Private Member Functions

        //- Disallow default bitwise copy construct
        multiCycleEngineTimeEvo(const multiCycleEngineTimeEvo&);

        //- Disallow default bitwise assignment
        void operator=(const multiCycleEngineTimeEvo&);
        
        //- Detect meshes names, start and end times lists 
        //  over all available mesh types in between specified
        //  start/end times, according to their validity range.
        //  If 'checkValidMeshList = true' it raises an error
        //  if one or more meshes have a duration limit below
        //  the starting validity of the following meshes.
        //  "casePath" defines the path where all meshes are
        //  located (it MUST NOT end with "/")
        void getMultiMeshStartEndTimes
        (
            const scalar& startTime,
            const scalar& endTime,
            const word& casePath,
            DynamicList<word>& meshesNames,
            DynamicList<word>& meshNamesPrefix,
            DynamicList<scalar>& meshesStartTimes,
            DynamicList<scalar>& meshesEndTimes,        
            const bool& checkValidMeshList=true,
            const bool& debug=false,
            const word meshDurationFileName="meshDurationEndTime.txt"
        );
        
        //- Detect target meshes to map results of each source mesh.
        //  It also gets all mapping information in terms of target
        //  subsets of mesh to consider.
        //  "casePath" defines the path where all meshes are
        //  located (it MUST NOT end with "/")
        //  <----- VERIFICARE che all'ultima mesh inserisca la mesh iniziale del ciclo!! <--------- IMPORTANTE!!
        void getMultiMeshMapInfo
        (
            const word& casePath,
            const DynamicList<word>& meshNamesPrefix,
            const DynamicList<word>& meshesNames,
            const DynamicList<scalar>& meshesEndTimes,
            DynamicList< DynamicList<word> >& meshNamesTargetMap,            
            DynamicList<bool>& meshNamesToMapToSubset,
            DynamicList< DynamicList< DynamicList<word> > >& targetSubsetNames,
            const bool& checkValidMeshList=true,
            const bool& debug=false,
            const word meshDurationFileName="meshDurationEndTime.txt",
            const word meshSubRegionsFileName="meshSubRegions.txt"
        );
        
        //- Detect meshes names, start and end times lists 
        //  according to the available meshes for the type with
        //  prefix 'meshPrefix' (e.g. "case" or"intakeClosed" or etc.)
        //  in between specified start/end times.
        //  If 'checkValidMeshList = true' it raises an error
        //  if one or more meshes have a duration limit below
        //  the starting validity of the following meshes. 
        //  "casePath" defines the path where all meshes are
        //  located (it MUST NOT end with "/") 
        void getMeshTypeStartEndTimes
        (
            const scalar& startTime,
            const scalar& endTime,
            const word& casePath,
            const word& meshPrefix,
            DynamicList<word>& meshesNames,
            DynamicList<scalar>& meshesStartTimes,
            DynamicList<scalar>& meshesEndTimes,           
            const bool& checkValidMeshList=true,
            const bool& debug=false,
            const word meshDurationFileName="meshDurationEndTime.txt"
        );
        
        //- Read a variable of TypeI from:
        //  -) filename 'controlVarFileNameToRead'
        //  -) dictionary 'controlVarDictName' inside filename
        //  and store inside 'controlVar' according to
        //  the related multiple meshes:
        //  -) names 'meshesNames', starting with prefix 'meshPrefix'
        //  -) start times 'meshesStartTimes'
        //  -) end times 'meshesEndTimes'
        //  between startTime and endTime (CONSISTENT with those used
        //  for 'getMeshTypeStartEndTimes').
        //  The variable of TypeI will be constant inside 1 mesh case.
        template<class TypeI>
        void readMultiVariableConstInMesh
        (
            DynamicList<TypeI>& controlVar,
            const fileName& controlVarFileNameToRead,
            const word& controlVarDictNameToRead,
            const scalar& startTime,
            const scalar& endTime,
            const word& meshPrefix,
            const DynamicList<word>& meshesNames,
            const DynamicList<scalar>& meshesStartTimes,
            const DynamicList<scalar>& meshesEndTimes,
            const bool& debug=false
        );
        
        //- Read a variable of TypeI from:
        //  -) filename 'controlVarFileNameToRead'
        //  -) dictionary 'controlVarDictName' inside filename
        //  and store inside 'controlVar' according to
        //  the related multiple meshes:
        //  -) names 'meshesNames', starting with prefix 'meshPrefix'
        //  -) start times 'meshesStartTimes'
        //  -) end times 'meshesEndTimes'
        //  between startTime and endTime (CONSISTENT with those used
        //  for 'getMeshTypeStartEndTimes').
        //  The variable of TypeI will be a list inside 1 mesh case,
        //  hence it can be varied inside 1 mesh case, according to
        //  'controlVarStartTime' times list.
        template<class TypeI>
        void readMultiVariableDynamicInMesh
        (
            DynamicList< DynamicList<TypeI> >& controlVar,
            DynamicList< DynamicList<scalar> >& controlVarStartTime,
            const fileName& controlVarFileNameToRead,
            const word& controlVarDictNameToRead,
            const scalar& startTime,
            const scalar& endTime,
            const word& meshPrefix,
            const DynamicList<word>& meshesNames,
            const DynamicList<scalar>& meshesStartTimes,
            const DynamicList<scalar>& meshesEndTimes,
            const bool& debug=false
        );
        
        //- Write description...
        void calcTimesToWrite
        (
            DynamicList< DynamicList<scalar> >& timesToWrite,
            const fileName& timesToWriteFileNameToRead,
            const word& writeIntervalDictNameToRead,
            const scalar& startTime,
            const scalar& endTime,
            const word& meshPrefix,
            const DynamicList<word>& meshesNames,
            const DynamicList<scalar>& meshesStartTimes,
            const DynamicList<scalar>& meshesEndTimes,
            const bool& debug=false
        );
        
        //- Update curCycle identifiers
        void updateCurCycleIdentifiers
        (
            const label& curCycleNow
        );
        
        //- Initialize the dynamic lists of control variables
        //  for each mesh type (all 0 elements)
        void initDynamicLists();


public:

    // Constructors

        //- Construct from objectRegistry arguments
        multiCycleEngineTimeEvo
        (
            const dictionary multiCycleDict,
            const word& name,
            const fileName& rootPath,
            const fileName& caseName,
            const fileName& systemName = "system",
            const fileName& constantName = "constant",
            const fileName& dictName = "engineGeometry"
        );

    // Destructor

        virtual ~multiCycleEngineTimeEvo()
        {}


    // Member Functions

        // Access

            // General variables
            
                const scalar& cycleDuration()
                {
                    return cycleDuration_;
                }
                
                const fileName& engineControlDictFileName()
                {
                    return engineControlDictFileName_;
                }
        
            // Engine cycles operations control
            
                const label& nTotCycles()
                {
                    return nTotCycles_;
                }
                
                const scalar& cycleStartTime()
                {
                    return cycleStartTime_;
                }
                
                const scalar& cycleEndTime()
                {
                    return cycleEndTime_;
                }                
                
                scalar& startTime()
                {
                    return startTime_;
                }
                
                const scalar& endTime()
                {
                    return endTime_;
                }
                
                const label& nCycleStartTime()
                {
                    return nCycleStartTime_;
                }
                
                const label& nCycleEndTime()
                {
                    return nCycleEndTime_;
                }
                
                const label& curCycle()
                {
                    return curCycle_;
                }
                
            // Control variables for global mesh list (including different mesh types)
            // to define the simulation sequence.
            
                const label& nMeshes()
                {
                    return nMeshes_;
                }
                    
                const DynamicList<word>& meshNames()
                {
                    return meshNames_;
                }
                
                const DynamicList<word>& meshNamesPrefix()
                {
                    return meshNamesPrefix_;
                }
                
                const DynamicList<scalar>& startTimes()
                {
                    return startTimes_;
                }
                
                const DynamicList<scalar>& endTimes()
                {
                    return endTimes_;
                }
                
                const DynamicList< DynamicList<word> >& meshNamesTargetMap()
                {
                    return meshNamesTargetMap_;
                }
                
                const DynamicList<bool>& meshNamesToMapToSubset()
                {
                    return meshNamesToMapToSubset_;
                }
                
                const DynamicList< DynamicList< DynamicList<word> > >& targetSubsetNames()
                {
                    return targetSubsetNames_;
                }
                
                 
            // Control variables for each mesh type (dynamic and closed manifolds meshes)
            
                const wordList& meshTypesPrefix()
                {
                    return meshTypesPrefix_;
                }
                
                const DynamicList< DynamicList<word> >& meshNamesMT()
                {
                    return meshNamesMT_;
                }
                
                const DynamicList< DynamicList<scalar> >& startTimesMT()
                {
                    return startTimesMT_;
                }
                
                const DynamicList< DynamicList<scalar> >& endTimesMT()
                {
                    return endTimesMT_;
                }
                
                            
                // User-defined time-step
                
                const DynamicList< DynamicList<bool> >& multipleTimeStepsMT()
                {
                    return multipleTimeStepsMT_;
                }
                
                const DynamicList< DynamicList< DynamicList<scalar> > >& timeStepsMT()
                {
                    return timeStepsMT_;
                }
                
                const DynamicList< DynamicList< DynamicList<scalar> > >& startTimesForTimeStepsMT()
                {
                    return startTimesForTimeStepsMT_;
                }
                
                const DynamicList< DynamicList< DynamicList<scalar> > >& writeIntervalsForTimeStepsMT()
                {
                    return writeIntervalsForTimeStepsMT_;
                }
                
                            
                // Variable time-step
                
                const DynamicList< DynamicList<bool> >& adjustTimeStepMT()
                {
                    return adjustTimeStepMT_;
                }
                
                const DynamicList< DynamicList<scalar> >& maxCoMT()
                {
                    return maxCoMT_;
                }
                
                const DynamicList< DynamicList<scalar> >& maxDeltaTMT()
                {
                    return maxDeltaTMT_;
                }
                
                const DynamicList< DynamicList<scalar> >& maxDiMT()
                {
                    return maxDiMT_;
                }   
                
                const DynamicList< DynamicList<scalar> >& writeIntervalForAdjustMT()
                {
                    return writeIntervalForAdjustMT_;
                }         
                
                
                // Times to write control
                
                const DynamicList< DynamicList<bool> >& timeStepListMT()
                {
                    return timeStepListMT_;
                }
                
                const DynamicList< DynamicList< DynamicList<scalar> > >& timeStepValuesToWriteMT()
                {
                    return timeStepValuesToWriteMT_;
                }
                
            // Names of dictionaries
            
                // To read and write
                
                const word& adjustTimeStepMTDict()
                {
                    return adjustTimeStepMTDict_;
                }
                
                const word& maxCoMTDict()
                {
                    return maxCoMTDict_;
                }
                
                const word& maxDeltaTMTDict()
                {
                    return maxDeltaTMTDict_;
                }
                
                const word& maxDiMTDict()
                {
                    return maxDiMTDict_;
                }
                
                const word& timeStepsMTDictRead()
                {
                    return timeStepsMTDictRead_;
                }
                
                const word& writeIntervalsMTDictRead()
                {
                    return writeIntervalsMTDictRead_;
                }
                
                // To write only
                
                const word& multipleTimeStepsMTDictWrite()
                {
                    return multipleTimeStepsMTDictWrite_;
                }
                
                const word& startTimesForTimeStepsMTDictWrite()
                {
                    return startTimesForTimeStepsMTDictWrite_;
                }
                
                const word& timeStepsMTDictWrite()
                {
                    return timeStepsMTDictWrite_;
                }
                
                const word& writeIntervalsForTimeStepsMTDictWrite()
                {
                    return writeIntervalsForTimeStepsMTDictWrite_;
                }
                
                const word& timeStepListMTDictWrite()
                {
                    return timeStepListMTDictWrite_;
                }
                
                const word& timeStepValuesToWriteMTDictWrite()
                {
                    return timeStepValuesToWriteMTDictWrite_;
                }
                
            
            // Prefix paths for mesh generation and
            // multi-mesh simulations
            
            const word& meshPrefixPath()
            {
                return meshPrefixPath_;
            }
            
            const word& cycleIPrefixPath()
            {
                return cycleIPrefixPath_;
            }
            
            const word& curCyclePrefixPath()
            {
                return curCyclePrefixPath_;
            }
                
                    
            // Useful variables during multi-mesh simulations
            
            const scalar& curTheta()
            {
                return curTheta_;
            }



        // Operations
        
        //- Detect meshes names, start and end times lists 
        //  as well as mapping information, according to the
        //  available meshes in between specified start/end 
        //  times (inside or at the boundaries of 1 entire 
        //  engine cycle).
        //  If 'checkValidMeshList = true' it raises an error
        //  if one or more meshes have a duration limit below
        //  the starting validity of the following meshes. 
        //  "pathCycleI" defines the path where the engine
        //  cycle under investigation is located 
        //  (it MUST NOT end with "/").
        void setCurrCycleSimulationFeatures
        (
            const scalar& startTimeCycleI,
            const scalar& endTimeCycleI,
            const label& curCycleNow,
            const bool& checkValidMeshList=true,
            const bool& test=false,
            const bool& debug=false,
            const word meshDurationFileName="meshDurationEndTime.txt",
            const word meshSubRegionsFileName="meshSubRegions.txt"
        );
        
        //- Detect meshes names, start and end times lists, 
        //  according to the available meshes in between 
        //  specified start/end times (inside or at the 
        //  boundaries of 1 entire engine cycle).
        //  If 'checkValidMeshList = true' it raises an error
        //  if one or more meshes have a duration limit below
        //  the starting validity of the following meshes. 
        //  "pathCycleI" defines the path where the engine
        //  cycle to post-process is located 
        //  (it MUST NOT end with "/").
        void setCurrCyclePostProcessingFeatures
        (
            const scalar& startTimeCycleI,
            const scalar& endTimeCycleI,
            const label& curCycleNow,
            const bool& checkValidMeshList=true,
            const bool& test=false,
            const bool& debug=false,
            const word meshDurationFileName="meshDurationEndTime.txt",
            const word meshSubRegionsFileName="meshSubRegions.txt"
        );
        
        //- Detect mesh name, start/end times, and max duration
        //  of the mesh type belonging to prefix 'meshPrefix'
        //  (e.g. "case" or"intakeClosed" or etc.)
        //  whose startTime is immediately before timeI. 
        //  It returns also if the mesh has been found or not (foundPrevMesh).
        //  "casePath" defines the path where the mesh is
        //  located (it MUST NOT end with "/")
        void getPreviousMeshType
        (
            const scalar& timeI,
            const word& casePath,
            const word& meshPrefix,
            bool& foundPrevMesh,
            word& prevMeshName,
            scalar& prevMeshStartTime,
            scalar& prevMeshMaxDuration,
            scalar& prevMeshEndTime,
            const bool& debug=false,
            const word meshDurationFileName="meshDurationEndTime.txt"
        );
        
        //- Read the user-defined approach for the dynamic deformation
        //  of meshI created at time 'meshTime' from:
        //  -) filename 'dynMeshFileNameToRead'
        //  -) dictionary 'dynMeshDictNameToRead' inside filename
        //  and provide as output.
        word readDynamicMeshApproachForMeshI
        (
            const fileName& dynMeshFileNameToRead,
            const word& dynMeshDictNameToRead,
            const scalar& meshTime,
            const word& meshPrefix="case",
            const bool& debug=false
        );
        
        //- Read the next time for meshI (meshTime) where mesh 
        //  generation is imposed, according to a user-defined 
        //  list of times specified inside:
        //  -) filename 'timeForMeshGenFileNameToRead' (e.g. 'system/engineControlDict')
        //  -) dictionary 'timeForMeshGenDictNameToRead' inside filename
        //  for each mesh type.
        //  Provide the detected imposed next time as output.
        scalar readUserImposedNextTimeForMeshGen
        (
            const fileName& timeForMeshGenFileNameToRead,
            const word& timeForMeshGenDictNameToRead,
            const scalar& meshTime,
            const word& meshPrefix,
            const bool& debug=false
        );
               
                
                
                

        // TO KEEP AND CHECK
        bool run();
        
        void update(const scalar& deltaT);
        
        //- Implement functions to udpate:
        //  a) currTheta (check)
        //  b) curCycle
        //  c) path for curCycle
        //  d) path for mesh folder
        
       
       
       
       
       
        
        // Computation
            
            //- Round a scalar to the i-th place after comma, 
			//  with i = placesAfterComma
			scalar roundScalar
	        (
                const scalar& x, 
                const label& placesAfterComma,
                const bool& funcDebug = false
            );
            
            //- Run a command on the system terminal
            int systemc
            (
                const std::string& command, 
                const bool& funcDebug = false, 
                const bool& writeOnly = false
            );
            
            //- Run a command on the system terminal
            //  with an always activated print of the 
            //  ongoing operation.
            label runCommand
            (
                const std::string& cmd, 
                const bool& writeOnly = false,
                bool verbose = false
            );
            
            //- Check if a directory exist.
            //  "dirName" is the directory path, starting from the position where
            //  the utility which calls this function is run.
            bool dirExist(const word& dirName);
            
            //- Check if a file is empty
            bool emptyFile(std::ifstream& pFile);
            
            //- Check if a file exists
            bool fileExist
            (
                string fileName,
                bool verbose = false
            );
            
            //- Check if two files are identical
            bool identicalFiles
            (
                const word& filePathA, 
                const word& filePathB, 
                const word& basicFolderPath,
                const bool& test = false, 
                const bool& funcDebug = false
            );
            
            //- Converts angle from degrees to radiants
            scalar degToRad( const scalar deg);
            
            //- Set entryToEdit to newEntry inside dictionary
            //  at path fileToEditPath
            void setEntryToDict
            (
                const fileName& fileToEditPath,
                const fileName& entryToEdit,
                const fileName& newEntry,
                const bool& test = false,
                bool funcDebug = false
            );
            
            //- Remove entryToEdit inside dictionary
            //  at path fileToEditPath
            void removeEntryFromDict
            (
                const fileName& fileToEditPath,
                const fileName& entryToEdit,
                const bool& test = false,
                bool funcDebug = false
            );
            
            //- Converts any elem of TypeI into "word"
            template<class TypeI> 
            word typeToWord( const TypeI& elem);
            
            //- Converts any list of elem of TypeI into 
            //  a word
            template<class TypeI> 
            word typeListToWord( const List<TypeI>& elem);
            
            //- Check if 'timeVal' is inside 'timeList'
            //  and provides the index.
            label inTimeListCheck
            (
                const scalarList& timeList, 
                scalar& timeVal, 
                word timeListName = "",
                word additionalOutputInfo = "",
                bool onlyWarning = false
            );
            
            //- Check if 'timeVal' is inside 'timeList'
            //  and provides the index.
            //  Look only at time values corresponding
            //  to 'prefix' word inside a 'prefixList' of
            //  the same size of 'timeList'.
            label inTimeListCheck
            (
                const scalarList& timeList,
                const wordList& prefixList,
                scalar& timeVal, 
                const word& prefix,
                word timeListName = "",
                word additionalOutputInfo = "",
                bool onlyWarning = false
            );
            
            //- Check if 'fileName' starts with
            //  'prefix'
            bool startsWithPrefix
            (
                const string& fileName, 
                const string& prefix
            );
            
            //- Check if 'userWord' is inside 'wordList'
            //  and provides the index.
            label inWordListCheck
            (
                const wordList& wordList, 
                const word& userWord, 
                word wordListName = "",
                word additionalOutputInfo = "",
                bool onlyWarning = false
            );
        
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
