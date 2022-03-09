//- Identifies current engine phase

if(twoStrokesEngine)
{
     #include "getEnginePhaseTwoStrokes.H"
}
else
{
    #include "getEnginePhase.H"
}
