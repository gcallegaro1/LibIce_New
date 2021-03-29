                    if(parallelRun)
                    {
                        cmd += "setFields";
                        cmd += " -case ";
                        cmd += " case";
                        word angle = Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0 );
#                       include "getCaseName.H"
                    }
