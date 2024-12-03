// **** Calculate maximum duration of current mesh

#include "orderEnginePhases.H"

switch (currentPhase)
{
    case INTAKE:
        endTime = IVC;
        break;
    case EXHAUST:
        if(ordIVO < ordEVC)
        {
            endTime = IVO;
        }
        else
        {
            endTime = EVC;
        }
        break;
    case OVERLAP:
        endTime = EVC;
        break;
    case NO_OVERLAP:
        endTime = IVO;
        break;
    case COMPRESSION:
        endTime = EVO;
        break;
    default:
        FatalErrorIn("calcEndTimeMeshDeformation.H") << endl
            << "Not defined engine phase!" << endl
            << exit(FatalError);
}

if(gasInjection)
{
    #include "orderInjectionStartEnd.H"
    #include "orderEndTime.H"
    
    if(injPhase)
    {
        if(ordFEndTime > ordEOI)
        {
            endTime = ordEOI;
        }
    }
    else
    {
        if(ordFTime < ordSOI)
        {
            if(ordFEndTime > ordSOI)
            {
                endTime = ordSOI;
            }
        }  
    }     
}

while (endTime < iTime)
{
    endTime += engineCycles.cycleDuration();
}



//- Check if user-imposed maximum mesh duration
//  is before previously detected endTime
//  (when the user-imposed time is read, 
//  it has been already detected > iTime)
scalar userImposedEndTime = -1.0;

if(meshTypePrefix == "case")
{
    userImposedEndTime = userEndTimeForDynamicMesh;
}
else if(meshTypePrefix == "closedExhaust")
{
    userImposedEndTime = userEndTimeForClosedExhaustMesh;
}
else if(meshTypePrefix == "closedIntake")
{
    userImposedEndTime = userEndTimeForClosedIntakeMesh;
}
else
{
    FatalErrorIn("calcEndTimeMeshDeformation.H") << endl
            << "Not defined mesh type prefix!" << endl
            << exit(FatalError);
}

if(userImposedEndTime > 0)
{
    if(userImposedEndTime < endTime)
    {
        endTime = userImposedEndTime; 
    }
}


