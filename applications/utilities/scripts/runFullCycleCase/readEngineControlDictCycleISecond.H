// ****** READ and SET simulation features of current cycle to simulate from "system/engineControlDict" - 2nd PART

// * * Additional information * * //  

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
                            
        setTheFields[meshIndex] = true;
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
                            
        runSetPressureLaplacian[meshIndex] = true;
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


