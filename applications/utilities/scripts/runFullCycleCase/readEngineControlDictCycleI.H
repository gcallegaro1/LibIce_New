// ****** READ and SET simulation features of current cycle to simulate from "system/engineControlDict" - 1st PART

// * * Handle iCycle start-time * * // 

scalar iCycleStartTime = -1;

//- At simulation start cycle, check if startTime of operations is > cycleStartTime
//  (namely, only a portion of the current cycle needs to be simulated).
//  If yes, use startTime, else use cycleStartTime.
if
(
    engineCycles.nCycleStartTime() == iCycle
    &&
    engineCycles.startTime() > engineCycles.cycleStartTime()
)
{
    iCycleStartTime = engineCycles.startTime();
}
else
{
    iCycleStartTime = engineCycles.cycleStartTime();
}



// * * Handle iCycle end-time * * // 

scalar iCycleEndTime = -1;

//- At simulation end cycle, check if endTime of operations is < cycleEndTime
//  (namely, only a portion of the current cycle needs to be simulated).
//  If yes, use endTime, else use cycleEndTime.
if
(
    engineCycles.nCycleEndTime() == iCycle
    &&
    engineCycles.endTime() < engineCycles.cycleEndTime()
)
{
    iCycleEndTime = engineCycles.endTime();
}
else
{
    iCycleEndTime = engineCycles.cycleEndTime();
}





// * * Set simulation features of current cycle to simulate * * //  
//     (start/end times lists, mapping priorities, controlDict options, etc.)  

//- First, save the previously simulated meshName, according to old mesh list
word prevMeshName = "";

if(iMesh > 0)
{
    label prevMeshIndex = iMesh-1;
    word prevMeshIndexName = Foam::name(prevMeshIndex);
    
    prevMeshName = engineCycles.meshNames()[prevMeshIndex];
    
    Info << "--------------------------------" << endl;
    Info << "Before updating simulation features inside cycle n." << iCycle << " :" << endl;
    Info << "--> Previously simulated mesh name  = '" << prevMeshName << "'" << endl;
    Info << tab << "has the following index inside 'meshNames' list  = " << prevMeshIndexName << endl;
    Info << "--> Current mesh index  = '" << Foam::name(iMesh) << "'" << endl;
}


//- Then, set simulations features
engineCycles.setCurrCycleSimulationFeatures
(
    iCycleStartTime,
    iCycleEndTime,
    iCycle,
    true,
    writeOnlyCommands,
    debug
);


//- Finally, get the new index 'iMesh' inside updated mesh list,
//  and update current 'iMesh' value.
if(iMesh > 0)
{
    word globalMeshPrefix = engineCycles.curCyclePrefixPath();
    word warningInfoIMesh = "Removed previously simulated case '"+globalMeshPrefix+"/"+prevMeshName+"' from 'meshNames' list! "
                                +"Impossible to update current mesh index inside new 'meshNames' list!";
                                
    label newPrevMeshIndex = engineCycles.inWordListCheck
                                            (
                                                engineCycles.meshNames(),
                                                prevMeshName,
                                                "meshNames",
                                                warningInfoIMesh,
                                                false
                                            );
                                            
    iMesh = newPrevMeshIndex+1;
       
    Info << "After updating simulation features inside cycle n." << iCycle << " :" << endl;
    Info << "--> Previously simulated mesh name  = '" << prevMeshName << "'" << endl;
    Info << tab << "has NOW the following index inside the updated 'meshNames' list  = " << newPrevMeshIndex << endl;
    Info << "--> Current mesh index  = '" << Foam::name(iMesh) << "'" << endl;
    Info << "--------------------------------" << endl;
}
                                        
                                        



// * * Define options for "exceptional" simulation startTimes and handles exceptions * * //

//- startTime inside mesh 
//  (e.g. restart a previously interrupted simulation in the middle of a mesh-case).
//  In this case, ONLY 1 case should be detected.
bool isFirstCaseWithTimeInsideMesh = false;

//- startTime where only mapFields of final results must be carried out on the next mesh case
//  (e.g. restart a previously interrupted simulation in the middle of a mesh-case)
//  In this case, multiple mesh types could be detected!
bool isFirstCaseMapOnly = false;

//- Skip to next mesh case, as this case has already been simulated and mapped!
bool skipToNextMesh = false;

//- Check if this is an exceptional startTime
#include "checkIsSpecialFirstCaseToRun.H"




// * * Additional information * * //  

//- Additional options needed by the user for running mpirun
string userOptionForMpirun(engineControlDict.lookupOrDefault<string>("userOptionForMpirun", "none"));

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


//- Read if running setFields every cycle or not
Switch setTheFieldsEveryCycle(engineControlDict.lookupOrDefault("setFieldsEveryCycle",false));

//- Read when do setFields and on which mesh type (prefix of engineCycles.meshTypesPrefix())
boolList setTheFields(engineCycles.nMeshes(), false);

if 
(
    engineControlDict.found("setFields")
    &&
    (setTheFieldsEveryCycle || (iCycle == engineCycles.nCycleStartTime()))
)
{  
    //---> Ordered list of user-defined setFields to do
    List< Tuple2< word,scalar > > userDefSetFields(engineControlDict.lookup< List< Tuple2< word,scalar > > >("setFields"));
    
    forAll(userDefSetFields, valI)
    {
        word meshPrefixI = userDefSetFields[valI].first();        
        scalar timeI = userDefSetFields[valI].second(); 
        
        timeI = engineCycles.roundScalar(timeI,1,debug);
        
        
        //- First, handle meshPrefix issues
        wordList availableMeshPrefix = engineCycles.meshTypesPrefix();
        bool foundPrefix = false;
        
        forAll(availableMeshPrefix, meshTypeI)
        {
            if(availableMeshPrefix[meshTypeI] == meshPrefixI)
            {
                foundPrefix = true;
                break;
            }
        }
        
        if(!foundPrefix)
        {
            FatalErrorIn
                (
                    "runFullCycleCase.C"
                )   << tab << tab << "Mesh prefix '" << meshPrefixI << "' specified for 'setFields' option does not exist!" << nl
                    << tab << tab << "Please specify a mesh prefix among the following: " << availableMeshPrefix
                    << abort(FatalError);
        }
        
        
        //- Then, get the global mesh index at user-defined time
        //  for the user-defined mesh prefix
        word warningInfoSetF = "Specified 'setFields' option for a mesh start-time which DOES NOT EXIST or which is OUTSIDE the "
                                +Foam::name(engineCycles.startTime())+" - "+Foam::name(engineCycles.endTime())+" [CAD] interval!";
                            
        label meshIndex = engineCycles.inTimeListCheck
                                        (
                                            engineCycles.startTimes(),
                                            engineCycles.meshNamesPrefix(),
                                            timeI, 
                                            meshPrefixI,
                                            "startTimes",
                                            warningInfoSetF,
                                            true
                                        );
        
        if(meshIndex > -1)
        {                    
            setTheFields[meshIndex] = true;
        }
        else
        {
            Info << "--> 'setFields' at time = " << timeI << " [CAD] related to mesh prefix '" << meshPrefixI << "' WILL NOT be performed!" << endl;
        }
    }
}


//- Read when do setPressureLaplacian and on which mesh type (prefix of engineCycles.meshTypesPrefix())
boolList runSetPressureLaplacian(engineCycles.nMeshes(), false);

if (engineControlDict.found("setPressureLaplacian"))
{  
    //---> Ordered list of user-defined setFields to do
    List< Tuple2< word,scalar > > userDefPressureLaplacian(engineControlDict.lookup< List< Tuple2< word,scalar > > >("setPressureLaplacian"));
    
    forAll(userDefPressureLaplacian, valI)
    {
        word meshPrefixI = userDefPressureLaplacian[valI].first();        
        scalar timeI = userDefPressureLaplacian[valI].second(); 
        
        timeI = engineCycles.roundScalar(timeI,1,debug);
        
        
        //- First, handle meshPrefix issues
        wordList availableMeshPrefix = engineCycles.meshTypesPrefix();
        bool foundPrefix = false;
        
        forAll(availableMeshPrefix, meshTypeI)
        {
            if(availableMeshPrefix[meshTypeI] == meshPrefixI)
            {
                foundPrefix = true;
                break;
            }
        }
        
        if(!foundPrefix)
        {
            FatalErrorIn
                (
                    "runFullCycleCase.C"
                )   << tab << tab << "Mesh prefix '" << meshPrefixI << "' for 'setPressureLaplacian' option does not exist!" << nl
                    << tab << tab << "Please specify a mesh prefix among the following: " << availableMeshPrefix
                    << abort(FatalError);
        }
        
        
        //- Then, get the global mesh index at user-defined time
        //  for the user-defined mesh prefix
        word warningInfoSetPL = "Specified a 'setPressureLaplacian' option for a mesh start-time which DOES NOT EXIST or which is OUTSIDE the "
                                +Foam::name(engineCycles.startTime())+" - "+Foam::name(engineCycles.endTime())+" [CAD] interval!";
                            
        label meshIndex = engineCycles.inTimeListCheck
                                        (
                                            engineCycles.startTimes(),
                                            engineCycles.meshNamesPrefix(),
                                            timeI, 
                                            meshPrefixI,
                                            "startTimes",
                                            warningInfoSetPL,
                                            true
                                        );
        
        if(meshIndex > -1)
        {                    
            runSetPressureLaplacian[meshIndex] = true;
        }
        else
        {
            Info << "--> 'setPressureLaplacian' at time = " << timeI << " [CAD] related to mesh prefix '" << meshPrefixI << "' WILL NOT be performed!" << endl;
        } 
    }
}


//- Is active a more strict method for Lagrangian mapping? (CHECK IF DEPRECATED ENTRY! It is available ONLY in LibICE-2.2.x) <------
Switch forceLagrangianInMapping("off");
if(engineControlDict.found("forceLagrangianMapping"))
{
    forceLagrangianInMapping =
        Switch(engineControlDict.lookup("forceLagrangianMapping"));
}


//- Name of utility for mapping results from mesh to mesh
word fieldMapperName("engineMapFields");
if(engineControlDict.found("fieldsMapperName"))
{
    fieldMapperName = word(engineControlDict.lookup("fieldsMapperName"));
}

Switch conservativeMapping(false);
if(engineControlDict.found("conservativeMapping"))
{
    conservativeMapping = Switch(engineControlDict.lookup("conservativeMapping"));
}

if(conservativeMapping)
{
    Info << "Conservative mapping is active" << endl;
}   
    
//- Which map method do you want to use for the 'fieldMapperName'?
word mapMethod("interpolate");
if(engineControlDict.found("mapMethod"))
{
    mapMethod = word(engineControlDict.lookup("mapMethod"));
}

    
//- Which utility do you want to use for decomposing the fields?
word decomposeUtilityName("decomposePar");
if(engineControlDict.found("decomposeUtilityName"))
{
    decomposeUtilityName = word(engineControlDict.lookup("decomposeUtilityName"));
}


//- Which utility do you want to use for reconstructing the fields?
word reconstructUtilityName("reconstructPar");
if(engineControlDict.found("reconstructUtilityName"))
{
    reconstructUtilityName = word(engineControlDict.lookup("reconstructUtilityName"));
}


// * * Combustion solver * * //    
    
#include "readCombustionSolverFeatures.H"

#include "checkCombustionSolver.H"


