// * * * Read combustion solver features * * * //

//- Should the combustion solver be activated?
boolList combustionSolverOn(engineCycles.nMeshes(), false);

//- Is combustion simulation enabled?
Switch combustionEnabled("off");

if(engineControlDict.found("combustionEnabled"))
{
    combustionEnabled = Switch(engineControlDict.lookup("combustionEnabled"));
}

//- Detect if combustion solver was already active 
//  (avoid problems in case the user specifies to activate the solver when it is already active)
boolList combustionSolverWasOff(engineCycles.nMeshes(), true);
    
    
//- Read combustion solver features
word combustionSolverName("none");
scalar combustionSolverStart = -1.0;
scalar combustionSolverStop = -1.0;

if(combustionEnabled)
{
    Info << nl << "Combustion simulation enabled with: " << endl;
    
    scalar tol = 0.001;
    
    bool startTimeAfterCombustionStart = false;
    bool isDefaultCombustionStop = true;
    
    //-- Read combustion solver
    if(engineControlDict.found("combustionSolverName"))
    {
        combustionSolverName = word(engineControlDict.lookup("combustionSolverName"));
    }
    else
    {
        FatalErrorIn
            (
                "runFullCycleCase.C"
            )   << tab << tab << "combustionSolverName not found in engineControlDict dictionary. " << nl
                << tab << tab << "Please add this entry" << nl
                << tab << tab << "OR" << nl 
                << tab << tab << "disable the combustion simulation with 'combustionEnabled off' entry in engineControlDict dictionary."
                << abort(FatalError);
    }
    
    Info << "--> solver name: " << combustionSolverName << endl;
    
    
    
    //-- Read combustion solver start
    if(engineControlDict.found("combustionSolverStart"))
    {
        scalar readStartTime(engineControlDict.lookup<scalar>("combustionSolverStart"));
        combustionSolverStart = readStartTime;
    }
    else
    {
        FatalErrorIn
            (
                "runFullCycleCase.C"
            )   << tab << tab << "combustionSolverStart not found in engineControlDict dictionary. " << nl
                << tab << tab << "Please add this entry" << nl
                << tab << tab << "OR" << nl 
                << tab << tab << "disable the combustion simulation with 'combustionEnabled off' entry in engineControlDict dictionary."
                << abort(FatalError);
    }
    
    
    //-- Check if startTime is AFTER combustionSolverStart
    if
    (
        engineCycles.nCycleStartTime() == iCycle
        &&
        engineCycles.startTime() > combustionSolverStart
    )
    {
        startTimeAfterCombustionStart = true;
    }
    
    
    //-- Check if combustion solver starts are included in startTimes list   
    
    //- Get the global mesh index at combustion
    //  start-time for the mesh with "case" prefix.
    //  If not found, raise an error.
    word warningInfoCombStart = "";
    
    if(startTimeAfterCombustionStart)
    {
        warningInfoCombStart = "Full-cycle simulation at cycle n."+Foam::name(iCycle )+" started at "
                            +Foam::name(engineCycles.startTime())
                            +" [CAD] AFTER the user-specified value of combustion solver start = "
                            +Foam::name(combustionSolverStart)+" [CAD]";
    }
    else
    {
        warningInfoCombStart = "Entry 'combustionSolverStart' is not a start-time of any mesh with 'case' prefix. Please specify a value according to available 'case' meshes!";
    }
    
    label meshIndexCombStart = engineCycles.inTimeListCheck
                                                (
                                                    engineCycles.startTimes(),
                                                    engineCycles.meshNamesPrefix(),
                                                    combustionSolverStart, 
                                                    "case",
                                                    "startTimes",
                                                    warningInfoCombStart,
                                                    startTimeAfterCombustionStart
                                                );
    
    Info << "--> solver start time [CAD]: " << combustionSolverStart << endl;

    
      
    
    //-- Read engine phases
    scalar  EVO = 0;
    scalar  EVC = 0;
    scalar  IVO = 0;
    scalar  IVC = 0;

    word exhaustValveLiftProfileName(engineControlDict.lookupOrDefault<word>("exhaustValveLiftProfileName", "exhaustValveLift"));
    word intakeValveLiftProfileName(engineControlDict.lookupOrDefault<word>("intakeValveLiftProfileName", "intakeValveLift"));
    Switch calcValvesOpenClose(engineControlDict.lookupOrDefault("calcValvesOpenClose",false)); //REMOVE ASAP!!
    
    if(calcValvesOpenClose)
    {
        //Calculate EVO,EVC,IVO,IVC from valvesLift profiles
        #include "calcValvesOpenClose.H"
    }
    else
    {
        EVO = readScalar(engineControlDict.lookup("EVO"));
        EVC = readScalar(engineControlDict.lookup("EVC"));
        IVO = readScalar(engineControlDict.lookup("IVO"));
        IVC = readScalar(engineControlDict.lookup("IVC"));
    }
    
    
    
    //-- Read combustion solver stop
    if(engineControlDict.found("combustionSolverStop"))
    {
        isDefaultCombustionStop = false;
        
        scalar readStopTime(engineControlDict.lookup<scalar>("combustionSolverStop"));
        combustionSolverStop = readStopTime;
                 
        if(combustionSolverStop < (combustionSolverStart+tol))
        {
            FatalErrorIn
                (
                    "runFullCycleCase.C"
                )   << tab << tab << "combustionSolverStop time " << combustionSolverStop << nl
                    << tab << tab << "is BEFORE or EQUAL" << nl
                    << tab << tab << "combustionSolverStart time " << combustionSolverStart << nl
                    << tab << tab << "Please insert a 'combustionSolverStop' time which is AFTER the 'combustionSolverStart' time."
                    << abort(FatalError);
        }
    }
    else
    {          
            //-- Impose values of combustionSolverStop to EVO.
            //   If EVO detected before combustionSolverStart time,
            //   shift EVO of 1 cycle duration.
            scalar firstFoundEVO = EVO;
            
            if(combustionSolverStart > firstFoundEVO)
            {
                firstFoundEVO += engineCycles.cycleDuration();
            }
            
            //-- Handle case with combustion start-time == EVO
            if
            (
                combustionSolverStart < (firstFoundEVO+tol)
                &&
                combustionSolverStart > (firstFoundEVO-tol)
            )
            {
                FatalErrorIn
                    (
                        "runFullCycleCase.C"
                    )   << tab << tab << "combustionSolverStart time " << combustionSolverStart << nl
                        << tab << tab << "is EQUAL to" << nl
                        << tab << tab << "EVO time " << firstFoundEVO << nl
                        << tab << tab << "Please insert a 'combustionSolverStart' time which is LOWER than EVO time."
                        << abort(FatalError);
            }
            
            combustionSolverStop = firstFoundEVO;
    }
    
    //-- Check if combustion solver stop is included in endTimes list
    
    //- Get the global mesh index at combustion
    //  start-time for the mesh with "case" prefix.
    //  If not found, raise an error.
    word warningInfoCombEnd = "";
    
    if(isDefaultCombustionStop)
    {
        warningInfoCombEnd = "Full-cycle simulation will end at "
                            +Foam::name(engineCycles.endTime())
                            +" [CAD] BEFORE the default value of combustion solver stop = "
                            +Foam::name(combustionSolverStop)+" [CAD]";
    }
    else
    {
        warningInfoCombEnd = "Entry 'combustionSolverStop' is not a start-time of any mesh with 'case' prefix. Please specify a value according to available 'case' meshes!";
    }
    
    label meshIndexCombStop = engineCycles.inTimeListCheck
                                            (
                                                engineCycles.endTimes(),
                                                engineCycles.meshNamesPrefix(),
                                                combustionSolverStop, 
                                                "case",
                                                "endTimes",
                                                warningInfoCombEnd,
                                                isDefaultCombustionStop
                                            );
    
    Info << "--> solver stop time [CAD]: " << combustionSolverStop << nl << endl;
}


