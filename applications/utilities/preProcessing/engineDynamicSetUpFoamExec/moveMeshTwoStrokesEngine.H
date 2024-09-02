if(parallelRun)
{
    cmd = "decomposePar -case case"+angle;
    cmd += " -force";
    cmd += " # " + method;
    Info << "cmd = " << cmd << endl;
    systemc(cmd);

    cmd = " mpirun  -x LD_LIBRARY_PATH -x PATH -x MPI_BUFFER_SIZE -x WM_PROJECT_INST_DIR -x WM_PROJECT_DIR -x WM_PROJECT_VERSION -x FOAM_ETC ";
    if(hostFile)
    {
        cmd += " -machinefile " + hostName;
    }
    cmd +=  " -np " + Foam::name(np);

    cmd += " moveEngineDynamicMesh -parallel -case";
    cmd += " case"+angle;

    scalar endTime = -GREAT;
    
    //****
    
    scalar fTime = std::fmod(iTime, 720.0);
    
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
            FatalErrorIn("moveMesh.H") << endl
                << "dunno what to do" << endl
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

    cmd += " -endTime "+Foam::name(endTime);
    cmd += " -writeInterval 100"; // not required to write any output
    cmd += " # " + method;

    systemc(cmd);

    cmd = "rm -rf case"+angle+"/processor* #"+method;

    systemc(cmd);
}
else
{

    FatalErrorIn("moveMesh.H") << endl
        << "dunno what to do" << endl
        << exit(FatalError);

    cmd = " moveEngineDynamicMesh -case";
    cmd += " case"+angle;

    if(exPhase)
    {
        if(IVO>EVC)
        {
            cmd += " -endTime "+Foam::name(EVC);
        }
        else
        {
            cmd += " -endTime "+Foam::name(IVO);
        }
    }
    else if(overPhase)
    {
        cmd += " -endTime "+Foam::name(EVC);
    }
    else if(inPhase)
    {
        cmd += " -endTime "+Foam::name(IVC);
    }
    else if(noOverPhase)
    {
        cmd += " -endTime "+Foam::name(IVO);
    }

    cmd += " -writeInterval 100"; // not required to write any output
    Info << " cmd = " << cmd << endl;

    if(systemc(cmd) != 0)
    {
        Info << "Error in mesh motion" << endl;
        Info << "Mesh has not been moved" << endl;
        return 1;
    }
}
