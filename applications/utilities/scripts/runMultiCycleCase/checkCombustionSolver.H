// * * * Check if combustion solver is active and create fields at combustionSolverStarts times * * * //

if(combustionEnabled)
{
    //--    Detect if combustion solver was already active 
    //      (avoid problems in case the user specifies to activate the solver when it is already active)
    combustionSolverWasOff = true;
    
    if(combustionSolverOn)
    {
        combustionSolverWasOff = false;
    }
    
    
    forAll(combustionSolverStarts, timeI)
    {
        if
        (           
            engineCycles.startTimes()[iMesh] > (combustionSolverStarts[timeI]-1e-3)
            &&
            engineCycles.endTimes()[iMesh] < (combustionSolverStops[timeI]+1e-3)
        )
        {
            Info << nl << "   --> Combustion solver " << combustionSolverName << " is active from " 
            << engineCycles.startTimes()[iMesh] 
            << " [CAD] to "  
            << engineCycles.endTimes()[iMesh] 
            << " [CAD]" 
            << nl << endl;
            
            combustionSolverOn = true;
            
            //-Check, in case of restart, if during previous case the combustion solver was off
            label iMeshOLD = iMesh-1;         
            if(iMeshOLD > -1)
            {
                if
                (           
                    engineCycles.startTimes()[iMeshOLD] > (combustionSolverStarts[timeI]-1e-3)
                    &&
                    engineCycles.endTimes()[iMeshOLD] < (combustionSolverStops[timeI]+1e-3)
                )
                {
                    combustionSolverWasOff = false;
                }
            }
            
                
            break;
        }
        else
        {        
            combustionSolverOn = false;
        }
    }
    
    //--    Create fields only when a combustionSolverStarts time is detected and the combustion solver was not already active
    if
    (
        combustionSolverOn
        &&
        combustionSolverWasOff
    )
    {
        string cmd;
        
        //--    Create Tu field as copy of mapped T field
        Info << "--> Create Tu field as copy of mapped T field! <--" << endl;
        
        cmd = "";
        cmd += "cp ";
        cmd += "case";
        word angle = Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );
        #include "getCaseName.H"
        cmd += "/";
        cmd += Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0);
        cmd += "/T";

        cmd += " case";
        angle = Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );
        #include "getCaseName.H"
        cmd += "/";
        cmd += Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0);
        cmd += "/Tu";
        
        Info << "Running " << cmd << endl;

        label copyTtoTu = runCommand(cmd, test);
        if(copyTtoTu != 0)
        {
            Info << "Error " << cmd << "aborted" << endl;
            return 1;
        }

    }
}
