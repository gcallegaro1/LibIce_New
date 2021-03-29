                    {

                        word mapperName = engineControlDict.lookup("wallFilmMapperName");


                        cmd += mapperName;
                        cmd += " -case case";
                        word angle = Foam::name(engineCycles.endTimes()[iMesh] + iCycle*720.0);
                        angle = Foam::name(engineCycles.endTimes()[iMesh] + iCycle*720.0);
#                       include "getCaseName.H"

//                      label createdFaFields = system(cmd);

                        label createdFaFields = runCommand(cmd, test);

                        if(createdFaFields != 0)
                        {
                            Info << "Error in " << cmd << endl;
                            Info << "Simulation aborted" << endl;
                            return 1;
                        }

                    }
