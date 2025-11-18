/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 1991-2005 OpenCFD Ltd.
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM; if not, write to the Free Software Foundation,
    Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

Application
    moveDynamicMesh

Description
    Mesh motion and topological mesh changes utility.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"

#include "argList.H"
#include "OFstream.H"
#include "IFstream.H"
#include "timeSelector.H"
#include <thread>

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

label runCommand(const string& cmd, const bool& test)
{

    if(test)
    {
        Info << "Running " << cmd << endl;
        return 0;
    }
    else
    {
        //Info << "no test" << endl;
        //Info << "Running " << cmd << endl;
        label kk = system(cmd);
        return kk;
    }

}

int main(int argc, char *argv[])
{
    argList::addBoolOption
    (
        "test",
        "displays only the commands but does not run them"
    );
   
    argList::addOption
    (
        "nProc",
        "scalar",
        "set number of processors for the reconstruction"
    );

    #include "setRootCase.H"
    #include "createTime.H"

    const bool test = args.optionFound("test");

    word reconstructMeshUtilityName("reconstructParMesh");
    word reconstructUtilityName("reconstructPar");
    
    label nProcsRec = 1;

    if (args.optionReadIfPresent("nProc", nProcsRec))
    { 
        Info << "Number of processors selected for the reconstruction: " << nProcsRec << nl << endl;
    }
    else
    {
        Info << "Number of processors NOT provided, so 1 processor is selected for the reconstruction" << nl << endl;
    }    
    
    label nProcs = fileHandler().nProcs(args.path());

    // Read all time databases
    PtrList<Time> databases(nProcs);

    forAll(databases, proci)
    {
        /*Info<< "Reading database "
            << args.caseName()/fileName(word("processor") + name(proci))
            << endl;*/

        databases.set
        (
            proci,
            new Time
            (
                Time::controlDictName,
                args.rootPath(),
                args.caseName()/fileName(word("processor") + name(proci))
            )
        );
    }

    // Use the times list from the master processor
    // and select a subset based on the command-line options
    instantList timeDirs = timeSelector::select
    (
        databases[0].times(),
        args
    );

    Info << "Found " << timeDirs.size() << " times:" << endl;

    wordList timeList(timeDirs.size());

    // Loop over all times
    forAll(timeDirs, timeI)
    {
        // Set time for global database
        runTime.setTime(timeDirs[timeI], timeI);

        Info<< "Time = " << runTime.timeName() << endl;
        timeList[timeI] = runTime.timeName();
    }

    /////////////////////// Reconstruct First Case /////////////////////////////
    
    string cmdS;

    cmdS = "";

    Info << nl << "Reconstructing the first time-step" << endl;

    cmdS += reconstructMeshUtilityName;
    cmdS += " -time '";
    cmdS += timeList[0];
    cmdS += "' >log.reconstructParMesh_firstTimeStep";

    Info << nl << "Running " << cmdS << endl;

    label i1 = runCommand(cmdS, test);

    cmdS = "";

    cmdS += reconstructUtilityName;
    cmdS += " -time '";
    cmdS += timeList[0];
    cmdS += "' >log.reconstructMesh_firstTimeStep";

    Info << "Running " << cmdS << endl;

    label i2 = runCommand(cmdS, test);

    //////////////////////////////////////////////////////////////////////////

    label timeDirSize = timeDirs.size()-1;

    if(nProcsRec > timeDirSize)
    {
        Info << nl << "WARNING: Number of processors selected ("<< nProcsRec << ") higher than the time-step to be reconstructed (" << timeDirSize << ")" << nl 
        << "Number of procesors reduced to " << timeDirSize << nl << endl;
        nProcsRec = timeDirSize;
    }

    label timesForProc = timeDirSize/nProcsRec;
    label remainderTime = timeDirSize % nProcsRec;

    Info << nl << "Times for processor: " << timesForProc << endl;
    Info << "Remainder: " << remainderTime << endl;

    List<wordList> procTimes(nProcsRec);

    for (label i = 0; i < nProcsRec; ++i)
    {
        for (label j = i * timesForProc; j < (i + 1) * timesForProc; ++j)
        {
            procTimes[i].append(timeList[j+1]);
        }
    }

    for (label i = 0; i < remainderTime; ++i)
    {
        procTimes[i].append(timeList[nProcsRec * timesForProc + i]);
    }

    for (label i = 0; i < nProcsRec; ++i)
    {
        Info << "Processor " << i << ": ";
        for (word time : procTimes[i])
        {
            Info << time << " ";
        }
        Info << endl;
    }

    stringList cmd(nProcsRec);
  
    for(label i = 0; i < nProcsRec; ++i)
    {
        cmd[i] = "";
        #include "createReconstructMeshString.H"
    }

    Info << nl << "Running " << cmd << endl;

    std::thread threads[nProcsRec];

    for(label i = 0; i < nProcsRec; ++i)
    {
        threads[i] = std::thread(runCommand, cmd[i], test);
    }

    for(label i = 0; i < nProcsRec; ++i)
    {
        threads[i].join();
    }

    cmd.clear();
    cmd.resize(nProcsRec);
          
    for(label i = 0; i < nProcsRec; ++i)
    {
        cmd[i] = "";
        #include "createReconstructString.H"
    }

    Info << "Running " << cmd << endl;

    for(label i = 0; i < nProcsRec; ++i)
    {
        threads[i] = std::thread(runCommand, cmd[i], test);
    }

    for(label i = 0; i < nProcsRec; ++i)
    {
        threads[i].join();
    }

    Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
        << "  ClockTime = " << runTime.elapsedClockTime() << " s"
        << nl << endl;

    Info<< "End.\n" << endl;

    return 0;
}


// ************************************************************************* //
