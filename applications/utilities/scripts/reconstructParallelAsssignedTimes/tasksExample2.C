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

//#include <iostream>
//#include <thread>
#include <vector>
#include <mutex>

using namespace Foam;

const label totalTasks = 10; // Total number of tasks to execute
const label numProcessors = 2; // Number of processors

std::mutex mtx; // Mutex for synchronizing access to shared data

// Function representing a task
void doTask(label taskId, label processorId) {
    // Simulate task execution
    //this_thread::sleep_for(chrono::seconds(1)); // Simulate execution time
    
    // Print completion message
    std::lock_guard<std::mutex> lock(mtx);
    Info << "Task " << taskId << " completed by processor " << processorId << endl;
}

// Function for processor thread
void processorThread(label processorId) {
    while (true) {
        label taskId;
        { // Critical section to assign tasks
            std::lock_guard<std::mutex> lock(mtx);
            static label currentTask = 0; // Static variable to keep track of next task
            taskId = currentTask++;
        }
        
        if (taskId >= totalTasks) // If all tasks are done, exit thread
            break;
        
        doTask(taskId, processorId);
    }
}

int main() {
    std::vector<std::thread> processors;
    
    // Start processor threads
    for (label i = 0; i < numProcessors; ++i) {
        processors.emplace_back(processorThread, i);
    }
    
    // Join processor threads with main thread
    for (std::thread& processor : processors) {
        processor.join();
    }

    
    return 0;
}


// ************************************************************************* //
