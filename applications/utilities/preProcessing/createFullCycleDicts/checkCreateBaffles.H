// **** Check if create baffles

if(!createBafflesBeforeMeshMotion)
{
    Info<< "--------------------------------" << endl;
    Info<< "    Checking if create baffles" << nl << endl;
}


//- Create the baffles for ports coupling
if(intakePorts)
{
    //Create baffles only during intake and overlap, because intakePorts only are present
    if((currentPhase == INTAKE) || (currentPhase == OVERLAP))
    {
        if(!createBafflesBeforeMeshMotion)
        {
            Info<< "    Create baffles on final mesh to check the generation of ACMI patches" << nl << endl;
        }
        
        #include "createBaffles.H"
    }          
}
else if(ports)
{               
    //Detect user-defined engine phases in which the baffles are active
    bool activePort = false;
    word currPhaseName = word(enginePhaseName[currentPhase]);
    
    forAll(portsActivePhases, phaseI)
    {
        word userDefPhase = portsActivePhases[phaseI];
        if(userDefPhase == currPhaseName)
        {
            activePort = true;
            Info << "    ---> Ports are ACTIVE during " << userDefPhase << nl << endl;
            break;
        }
    }
    
    if(activePort)
    {
        if(!createBafflesBeforeMeshMotion)
        {
            Info<< "    Create baffles on final mesh to check the generation of ACMI patches" << nl << endl;
        }
        
        #include "createBaffles.H"
    }
    else
    {
        Info << "    ---> Ports are NOT ACTIVE during " << currPhaseName << nl << endl;
    }
}
else
{
    // Do nothing
}


if(!createBafflesBeforeMeshMotion)
{
    Info<< "--------------------------------" << endl;
}
