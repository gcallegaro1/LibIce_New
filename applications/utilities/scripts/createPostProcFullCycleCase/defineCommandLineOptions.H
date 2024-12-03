// **** Define command-line options

const bool debug  = args.optionFound("debug");
const bool verbose  = args.optionFound("verbose");
const bool writeOnlyCommands  = args.optionFound("writeOnlyCommands");
const bool force  = args.optionFound("force");
const bool copyFiles  = args.optionFound("copy");
const bool hardLinks  = args.optionFound("hardLinks");
const bool imposedCycleList  = args.optionFound("cycleList");


// * * Read user-defined start-time of the operations inside each cycle and update previously defined value * *

scalar userStartTime = -1.0;

if (args.optionReadIfPresent("startTime", userStartTime))
{
    //- Initialize user start-time
    userStartTime = engineCycles.roundScalar(userStartTime,1,debug);
    
    
    //- Handle user-specified "startTime" value
    scalar tol = 0.001;
    
    if(!(userStartTime > (engineCycles.cycleStartTime() - tol)))
    {
        FatalErrorIn("createPostProcFullCycleCase.C") << endl
        << "Specified a 'startTime' LOWER than 'cycleStartTime' = " << engineCycles.cycleStartTime() << "" << nl
        << "Please specify:" << nl
        << tab << "startTime >= cycleStartTime" << nl 
        << tab << "OR" << nl 
        << tab << "remove 'startTime' option." << endl 
        << exit(FatalError);
    }
    else
    {
        if(!(userStartTime < engineCycles.cycleEndTime()))
        {
            FatalErrorIn("createPostProcFullCycleCase.C") << endl
            << "Specified a 'startTime' GREATER or EQUAL to 'cycleEndTime' = " << engineCycles.cycleEndTime() << "" << nl
            << "Please specify:" << nl
            << tab << "startTime < cycleEndTime" << nl 
            << tab << "OR" << nl 
            << tab << "remove 'startTime' option." << endl 
            << exit(FatalError);
        }
    }
    
    //- Set start time inside each cycle from user preference
    iCycleStartTime = userStartTime;
    
    Info<< "--> Post processing will be prepared inside each cycle from user-defined startTime = " 
        << iCycleStartTime << " [CAD]" << endl;
}
else
{
    Info<< "--> Post processing will be prepared inside each cycle from the cycleStartTime = " 
        << iCycleStartTime << " [CAD]" << endl;
}


// * * Read user-defined end-time of the operations inside each cycle and update previously defined value * *

scalar userEndTime = -1.0;

if (args.optionReadIfPresent("endTime", userEndTime))
{
    //- Initialize user end-time
    userEndTime = engineCycles.roundScalar(userEndTime,1,debug);
    
    
    //- Handle user-specified "endTime" value      
    if(!(userEndTime > iCycleStartTime))
    {
        FatalErrorIn("createPostProcFullCycleCase.C") << endl
        << "Specified an 'endTime' LOWER or EQUAL to 'startTime' = " << iCycleStartTime << "" << nl
        << "Please specify:" << nl
        << tab << "startTime < endTime <= cycleEndTime" << endl 
        << tab << "OR" << nl 
        << tab << "remove 'endTime' option." << endl 
        << exit(FatalError);
    }
    else
    {
        if(userEndTime > engineCycles.cycleEndTime())
        {
            FatalErrorIn("createPostProcFullCycleCase.C") << endl
            << "Specified an 'endTime' GREATER than 'cycleEndTime' = " << engineCycles.cycleEndTime() << "" << nl
            << "Please specify:" << nl
            << tab << "startTime < endTime <= cycleEndTime" << endl 
            << tab << "OR" << nl 
            << tab << "remove 'endTime' option." << endl 
            << exit(FatalError);
        }
    }
    
    
    //- Set end time inside each cycle from user preference
    iCycleEndTime = userEndTime;
    
    Info<< "--> Post processing will be prepared inside each cycle until the user-defined endTime = " 
        << iCycleEndTime << " [CAD]" << endl;
}
else
{
    Info<< "--> Post processing will be prepared inside each cycle until the cycleEndTime = " 
        << iCycleEndTime << " [CAD]" << endl;
}



// * * Modify start and end cycles previously read from engineControlDict dictionary * *

labelList iCycleList;
label iCycleListLabel = 0;

if (args.optionReadIfPresent("cycleList", iCycleList))
{
    if(iCycleList.size() < 1)
    {
        FatalErrorIn(args.executable())
        << "Empty cycleList values! --> Please specify at least 1 value inside the list." << nl << nl
        << exit(FatalError);
    }
    else
    {
        Info<< "--> Post processing will be prepared for the following cycles selection: '";
        
        label lastICycleListItem = iCycleList.size() - 1;
        
        forAll(iCycleList, cyI)
        {
            Info<< iCycleList[cyI];
            
            if(cyI == lastICycleListItem)
            {
                Info<< "'";
            }
            else
            {
                Info<< " ";
            }
        }
        
        Info<< nl << endl;
    }
    
    //- Set iCycleStart with 1st value inside the iCycleList
    iCycleStart = iCycleList[iCycleListLabel];
    
    //- Set iCycleEnd with last value inside the iCycleList
    label lastICycleListItem = iCycleList.size() - 1;
    iCycleEnd = iCycleList[lastICycleListItem];
}   
else
{
    Info<< "--> Post processing will be prepared for the following cycles selection: '";
    
    label curCyI = iCycleStart;
      
    do
    {
        Info<< curCyI;
        
        if(curCyI == iCycleEnd)
        {
            Info<< "'";
        }
        else
        {
            Info<< " ";
        }
        
        curCyI++;
        
    }while(curCyI <= iCycleEnd);
    
    Info<< nl << endl;
}


