// **** Calculate maximum duration of current mesh (2-stroke engines)

#include "orderEnginePhases.H"
#include "orderEnginePhasesTwoStrokes.H"

//****

switch (currentPhase)
{
    case INTAKE:
        if(ordFTime < ordIVC)
        {
            endTime = IVC;
        }
        else
        {
            endTime = IVC2;
        }
        break;
    case EXHAUST:
        if(ordFTime < ordIVC)
        {
            if(ordIVO < ordEVC)
            {
                endTime = IVO;
            }
            else
            {
                endTime = EVC;
            }
        }
        else
        {
            if(intakePorts)
            {
                if(ordFTime < ordEVO2)
                {                     
                    endTime = EVC;
                }
                else
                {
                    if(ordFTime < ordIVC2)
                    {
                        if(ordIVO2 < ordEVC2)
                        {
                            endTime = IVO2;
                        }
                        else
                        {
                            endTime = EVC2;
                        }
                    }
                    else
                    {
                        endTime = EVC2;
                    }
                }
            }
            else
            {              
                if(ordIVO2 < ordEVC2)
                {
                    endTime = IVO2;
                }
                else
                {
                    endTime = EVC2;
                }
            }
        }
        break;
    case OVERLAP:
        if(ordFTime < ordIVC)
        {
            if(intakePorts && (ordIVC < ordEVC))
            {
                endTime = IVC;
            }
            else
            {
                endTime = EVC;
            }
        }
        else
        {
            if(intakePorts && (ordIVC2 < ordEVC2))
            {
                endTime = IVC2;
            }
            else
            {
                endTime = EVC2;
            }
        }
        break;
    case NO_OVERLAP:
        if(ordFTime < ordIVC)
        {
            endTime = IVO;
        }
        else
        {
            endTime = IVO2;
        }
        break;
    case COMPRESSION:
        if(ordFTime < ordEVO2)
        {
            endTime = EVO2;
        }
        else
        {
            endTime = EVO;
        }
        break;
    default:
        FatalErrorIn("calcEndTimeMeshDeformationTwoStrokesEngine.H") << endl
            << "Not defined engine phase!" << endl
            << exit(FatalError);
}

if(gasInjection)
{
    #include "orderInjectionStartEnd.H"
    #include "orderInjectionStartEndTwoStrokes.H"
    #include "orderEndTime.H"
    
    if(injPhase)
    {
        if(ordFEndTime > ordEOI)
        {
            if(ordFEndTime > ordEOI2)
            {
                endTime = ordEOI2;
            }
            else
            {
                if(ordFTime < ordSOI2)
                {
                    endTime = ordEOI;
                }
            }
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
        else
        {
            if(ordFTime < ordSOI2)
            {
                if(ordFEndTime > ordSOI2)
                {
                    endTime = ordSOI2;
                }    
            }        
        }   
    }
}

while (endTime < iTime)
{
    endTime += 720.0;
}
