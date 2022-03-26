//- Identifies current engine phase

if(twoStrokesEngine)
{
    #include "getEnginePhaseTwoStrokes.H"
     
    //- Detect the max/min crank angles of current engine phase
    #include "detectEnginePhaseRangesTwoStrokes.H"
}
else
{
    #include "getEnginePhase.H"
    
    //- Detect the max/min crank angles of current engine phase
    #include "detectEnginePhaseRanges.H"
}
