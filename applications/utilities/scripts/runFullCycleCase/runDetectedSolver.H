// ****** RUN the detected solver

{
    Info << "--> Starting simulation on" << endl;
    Info << tab << "case: " << caseName << endl;
    Info << tab << "from: " << caseStartTime << " [CAD]" << endl;
    Info << tab << "to: " << caseEndTime  << " [CAD]" << endl;
    
    scalar iMeshStartElapsedCpuTime = engineCycles.elapsedCpuTime();
    scalar iMeshStartElapsedClockTime = engineCycles.elapsedClockTime();
    
    string cmd = "";
    
    //- Handle parallel computation
    if(np > 1)
    {
        cmd += "mpirun";
        
        if(!(userOptionForMpirun == "none"))
        {
            cmd += " "+userOptionForMpirun;
        }
        
        if(hostFile)
        {
            cmd += " -machinefile "+hostName;
        }
        
        cmd += " -np "+Foam::name(np)+" ";
    }

    cmd += solverName;

    if(np > 1)
    {
        cmd += " -parallel";
    }

    cmd += " -case "+caseName;
    cmd += " > "+caseName+"/"+solverName+".log";
    
    label iSolver = engineCycles.runCommand(cmd, writeOnlyCommands, verbose);

    if(iSolver != 0)
    {
        Info<< "Error, solver aborted at "
            << cmd << " aborted" << endl;
        return 1;
    }
    
    scalar iMeshElapsedCpuTime = engineCycles.elapsedCpuTime() - iMeshStartElapsedCpuTime;
    scalar iMeshElapsedClockTime = engineCycles.elapsedClockTime()- iMeshStartElapsedClockTime;
    
    //- Print simulation duration of meshI
    Info<< "--> Completed simulation of case: " << caseName << " in"
        << "  ExecutionTime = "
        << iMeshElapsedCpuTime << " s"
        << "  ClockTime = "
        << iMeshElapsedClockTime << " s"
        << nl << endl;
            
    //- Print current duration of simulation, up to now
    Info<< "Until now, full-cycle simulation duration:"
        << "  ExecutionTime = "
        << engineCycles.elapsedCpuTime() << " s"
        << "  ClockTime = "
        << engineCycles.elapsedClockTime() << " s"
        << nl << endl;
}
