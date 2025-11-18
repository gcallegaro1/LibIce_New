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
    reconstructParallel

Description
    Parallel reconstruction script: it combines reconstructParMesh and 
    reconstructPar and assigns each processor a different time-step to process. 
    It assigns the time-steps according to the first processor that is free. 
    If the number of processors selected (with the -nProc option) is greater than 
    the number of time-steps, the number of processors is reduced to the 
    number of time-steps.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"

#include "argList.H"
#include "OFstream.H"
#include "IFstream.H"
#include "timeSelector.H"
#include <thread>
#include <vector>
#include <mutex>

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

std::mutex mtx; // Mutex for synchronizing access to shared data

word reconstructMeshUtilityName("reconstructParMesh");
word reconstructUtilityName("reconstructPar");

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

label runCommandTh(word time, label processorId, word utilityName)
{
    string cmdTh;

    cmdTh = "";
    cmdTh += utilityName;
    cmdTh += " -time '";

    cmdTh += time;

    cmdTh += "' >>log.";
    cmdTh += utilityName;
    cmdTh += "_processor";
    cmdTh += std::to_string(processorId);

    label kk = system(cmdTh);
    std::lock_guard<std::mutex> lock(mtx);

    //Info << "Finished " << cmdTh << " on processor" << processorId << endl;

    return kk;    
}

// Function for processor thread
//void processorThread(label processorId, wordList timeList, word utilityName, bool reset) {
void processorThread(label processorId, const wordList& timeList, word utilityName, bool reset) {
    while (true) {
        word time;
        { // Critical section to assign times
            std::lock_guard<std::mutex> lock(mtx);
            static label currentIndex = 1; // Static variable to keep track of next time index
            if (reset) {
                currentIndex = 1; // Reset the counter
                reset = false;
            }
            if (currentIndex >= timeList.size()) // If all times are done, exit thread
                break;
            Info << "Running " << utilityName << " -time " << timeList[currentIndex] << " on processorID "<< processorId <<endl;
            time = timeList[currentIndex++];
        }
        
        runCommandTh(time, processorId, utilityName);
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    timeSelector::addOptions(true, true);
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

    runCommand(cmdS, test);

    cmdS = "";

    cmdS += reconstructUtilityName;
    cmdS += " -time '";
    cmdS += timeList[0];
    cmdS += "' >log.reconstructMesh_firstTimeStep";

    Info << "Running " << cmdS << endl;

    runCommand(cmdS, test);

    /////////////////////// ReconstructParMesh in Parallel /////////////////////////////

    label timeDirSize = timeDirs.size()-1;

    if(nProcsRec > timeDirSize)
    {
        Info << nl << "WARNING: Number of processors selected ("<< nProcsRec << ") higher than the time-step to be reconstructed (" << timeDirSize << ")" << nl 
        << "Number of procesors reduced to " << timeDirSize << nl << endl;
        nProcsRec = timeDirSize;
    }

    Info << nl << "Running reconstructParMesh in parallel" << nl << endl;

    std::vector<std::thread> processors1;

    bool resetValue = false;
    
    // Start processor threads
    for (label i = 0; i < nProcsRec; ++i) {
        processors1.emplace_back(processorThread, i, ref(timeList), reconstructMeshUtilityName, resetValue);
    }
    
    // Join processor threads with main thread
    for (std::thread& processor : processors1) {
        processor.join();
    }

    /////////////////////// ReconstructPar in Parallel /////////////////////////////

    Info << nl << "Running reconstructPar in parallel" << nl << endl;

    resetValue = true;

    std::vector<std::thread> processors2;
    
    // Start processor threads
    for (label i = 0; i < nProcsRec; ++i) {
        processors2.emplace_back(processorThread, i, ref(timeList), reconstructUtilityName, resetValue);
        resetValue = false;
    }
    
    // Join processor threads with main thread
    for (std::thread& processor : processors2) {
        processor.join();
    }

    Info << endl;

    Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
        << "  ClockTime = " << runTime.elapsedClockTime() << " s"
        << nl << endl;

    Info<< "End.\n" << endl;

    return 0;
}


// ************************************************************************* //
