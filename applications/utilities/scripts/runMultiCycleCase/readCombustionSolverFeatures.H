// * * * Read combustion solver features * * * //

//- Should the combustion solver be activated?
Switch combustionSolverOn(false);

//- Is combustion simulation enabled?
Switch combustionEnabled("off");

if(engineControlDict.found("combustionEnabled"))
{
    combustionEnabled = Switch(engineControlDict.lookup("combustionEnabled"));
}

//- Detect if combustion solver was already active 
//  (avoid problems in case the user specifies to activate the solver when it is already active)
bool combustionSolverWasOff = true;
    
    
//- Read combustion solver features
word combustionSolverName("none");
DynamicList<scalar> combustionSolverStarts(0);
DynamicList<scalar> combustionSolverStops(0);

if(combustionEnabled)
{
    Info << nl << "Combustion simulation enabled with: " << endl;
    
    //-- Read combustion solver
    if(engineControlDict.found("combustionSolverName"))
    {
        combustionSolverName = word(engineControlDict.lookup("combustionSolverName"));
    }
    else
    {
        FatalErrorIn
            (
                "runMultiCycleCase.C"
            )   << "    --> combustionSolverName not found in engineControlDict dictionary. " << nl
                << "        Please add this entry" << nl
                << "            or " << nl 
                << "        disable the combustion simulation with 'combustionEnabled off' entry in engineControlDict dictionary."
                << abort(FatalError);
    }
    
    Info << "   --> solver name: " << combustionSolverName << endl;
    
    
    
    //-- Read combustion solver start
    if(engineControlDict.found("combustionSolverStarts"))
    {
        List<scalar> readStartList(engineControlDict.lookup< List<scalar> >("combustionSolverStarts"));
        combustionSolverStarts.append(readStartList);
    }
    else
    {
        FatalErrorIn
            (
                "runMultiCycleCase.C"
            )   << "    --> combustionSolverStarts list not found in engineControlDict dictionary. " << nl
                << "        Please add this entry list" << nl
                << "            or " << nl 
                << "        disable the combustion simulation with 'combustionEnabled off' entry in engineControlDict dictionary."
                << abort(FatalError);
    }
    
    //-- Check if combustion solver starts are included in startTimes list
    scalarList sTimes = engineCycles.startTimes(); 
    forAll(combustionSolverStarts, timeI)
    {  
        inTimeListCheck(sTimes, combustionSolverStarts[timeI], "startTimes");
    }
    
    Info << "   --> solver start times [CAD]: " << combustionSolverStarts << endl;

    
      
    
    //-- Read engine phases
    scalar  EVO = 0;
    scalar  EVC = 0;
    scalar  IVO = 0;
    scalar  IVC = 0;

    Switch twoStrokesEngine(engineControlDict.lookupOrDefault("twoStrokesEngine",false)); 
    
    Switch calcValvesOpenClose(engineControlDict.lookupOrDefault("calcValvesOpenClose",false)); //REMOVE ASAP!!
    
    if(calcValvesOpenClose)
    {
        #include "calcValvesOpenClose.H"                //Calculate EVO,EVC,IVO,IVC from valvesLift laws //NEW
    }
    else
    {
        EVO = readScalar(engineControlDict.lookup("EVO"));
        EVC = readScalar(engineControlDict.lookup("EVC"));
        IVO = readScalar(engineControlDict.lookup("IVO"));
        IVC = readScalar(engineControlDict.lookup("IVC"));
    }
    
    
    
    //-- Read combustion solver stop
    if(engineControlDict.found("combustionSolverStops"))
    {
        List<scalar> readStopList(engineControlDict.lookup< List<scalar> >("combustionSolverStops"));
        combustionSolverStops.append(readStopList);
        
        if(combustionSolverStops.size() != combustionSolverStarts.size())
        {
            FatalErrorIn
                (
                    "runMultiCycleCase.C"
                )   << "    --> Length of 'combustionSolverStops' list is different with respect to 'combustionSolverStarts' list! " << nl
                    << "        Please insert time lists of the same length."
                    << abort(FatalError);
        };
          
        forAll(combustionSolverStops, timeI)
        {                   
            if(combustionSolverStops[timeI] < combustionSolverStarts[timeI])
            {
                FatalErrorIn
                    (
                        "runMultiCycleCase.C"
                    )   << "    --> combustionSolverStops time " << combustionSolverStops[timeI] << nl
                        << "        is BEFORE" << nl
                        << "        combustionSolverStarts time " << combustionSolverStarts[timeI] << nl
                        << "        Please insert a 'combustionSolverStops' time which is AFTER the related 'combustionSolverStarts' time."
                        << abort(FatalError);
            }
        }
    }
    else
    {
        forAll(combustionSolverStarts, timeI)
        {           
            //-- Impose values of combustionSolverStops to first EVO detected after each combustionSolverStarts time 
            scalar startTimeI = combustionSolverStarts[timeI];
            scalar firstFoundEVO = EVO;
            
            while((firstFoundEVO-1e-3) < startTimeI) //Correct for 2-strokes engines!!
            {
                firstFoundEVO += 720;
            }
            
            combustionSolverStops.append(firstFoundEVO);
        }
    }
    
    //-- Check if combustion solver stops are included in endTimes list
    scalarList eTimes = engineCycles.endTimes();      
    forAll(combustionSolverStops, timeI)
    {  
        inTimeListCheck(eTimes, combustionSolverStops[timeI], "endTimes", true);
    }
    
    Info << "   --> solver stop times [CAD]: " << combustionSolverStops << nl << endl;
}








