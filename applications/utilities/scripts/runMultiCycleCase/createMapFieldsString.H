                    if(parallelRun)
                    {
                        cmd += "engineMapFields ";
                        cmd += " case";
                        word angle = Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );
#                       include "getCaseName.H"
                        cmd += " -parallelTarget ";
                        cmd += " -sourceTime ";
                        cmd += Foam::name(engineCycles.endTimes()[iMesh] + iCycle*720.0);
                        cmd += " -parallelSource ";
                        cmd += " -case ";
                        cmd += "case";
                        angle = Foam::name(engineCycles.endTimes()[iMesh] + iCycle*720.0);
#                       include "getCaseName.H"
                        if(forceLagrangianInMapping)
                        {
                            cmd += " -forceLagrangian";
                        }
                    }
                    else
                    {
                        cmd += "engineMapFields ";
                        cmd += " case";
                        word angle = Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );
#                       include "getCaseName.H"
                        cmd += " -sourceTime ";
                        cmd += Foam::name(engineCycles.endTimes()[iMesh] + iCycle*720.0);
                        cmd += " -case ";
                        cmd += "case";
                        angle = Foam::name(engineCycles.endTimes()[iMesh] + iCycle*720.0);
#                       include "getCaseName.H"
                        if(forceLagrangianInMapping)
                        {
                            cmd += " -forceLagrangian";
                        }

                    }
