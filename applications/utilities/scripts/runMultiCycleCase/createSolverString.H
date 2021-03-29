                    label startCycle = iCycle;
                    label endCycle = iCycle;
                    if
                    (
                        engineCycles.startTimes()[iMesh] + (engineCycles.endTimes()[iMesh] - engineCycles.startTimes()[iMesh])
                        >
                        720.0
                    )
                    {
//                        endCycle += 1;
                    }

                    Info << "startTime = " << engineCycles.startTimes()[iMesh] << ", endTime = " << engineCycles.endTimes()[iMesh] << endl;
                    Info << "startCycle = " << startCycle << ", endCycle = " << endCycle << endl;

                    if(parallelRun)
                    {
                        if(!hostFile)
                        {
                            cmd += "mpirun -np ";
                            cmd += Foam::name(np);
                            cmd += " ";
                        }
                        else
                        {
                            cmd += "mpirun -hostfile ";
                            cmd += hostName;
                            cmd += " ";
                        }

                        cmd += solverName;
                        cmd += " -case ";
                        cmd += " case";
                        word angle = Foam::name(engineCycles.startTimes()[iMesh] + startCycle*720.0 );
#                       include "getCaseName.H"
                        cmd += " -parallel";
                        cmd += " -startTime ";
                        cmd += Foam::name(engineCycles.startTimes()[iMesh] + startCycle*720.0 );
                        cmd += " -endTime ";

                        scalar curEndTime = engineCycles.endTimes()[iMesh] + endCycle*720.0 ;
                        scalar curWriteInterval = engineCycles.writeIntervals()[iMesh];

                        if( (engineCycles.endTimes()[iMesh] + endCycle*720.0) < engineCycles.multiCycleEndTime())
                        {
                            Info << "1: " <<  (engineCycles.endTimes()[iMesh] + endCycle*720.0) << ", " << engineCycles.multiCycleEndTime() << endl;
                            cmd += Foam::name(engineCycles.endTimes()[iMesh] + endCycle*720.0 );
                        }
                        else
                        {
                            isLastCase = true;
                            Info << "2: " <<  engineCycles.multiCycleEndTime()  << endl;
                            cmd += Foam::name(engineCycles.multiCycleEndTime());
                            curEndTime = engineCycles.multiCycleEndTime();
                            curWriteInterval = min(curWriteInterval, curEndTime - (engineCycles.startTimes()[iMesh] + endCycle*720.0));
                        }

                        cmd += " -deltaTheta ";
                        cmd += Foam::name(engineCycles.multiCycleDeltaT()[iMesh]);
                        cmd += " -writeInterval ";
                        cmd += Foam::name(curWriteInterval);
                    }
                    else
                    {
                        cmd += solverName;
                        cmd += " -case ";
                        cmd += " case";
                        word angle = Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );
#                       include "getCaseName.H"
                        cmd += " -startTime ";
                        cmd += Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );
                        cmd += " -endTime ";
                        cmd += Foam::name(engineCycles.endTimes()[iMesh] + iCycle*720.0 );
                        cmd += " -deltaTheta ";
                        cmd += Foam::name(engineCycles.multiCycleDeltaT()[iMesh]);
                        cmd += " -writeInterval ";
                        cmd += Foam::name(engineCycles.writeIntervals()[iMesh]);
                    }
