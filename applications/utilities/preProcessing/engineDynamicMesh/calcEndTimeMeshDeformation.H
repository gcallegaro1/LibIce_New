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
