                    if(parallelRun)
                    {
                        cmd += decomposeUtilityName;
                        cmd += " -case ";
                        cmd += " case";
                        word angle = Foam::name(engineCycles.startTimes()[iMesh+1] + iCycle*720.0 );

                        scalar angleVal = engineCycles.endTimes()[iMesh] + iCycle*720.0;

//#                       include "getCaseName.H"

		 				if(angleVal<10)
						{
						
						    Info << "caseStartTime = " << caseStartTime << endl;
							angle="000"+angle;							
						}
						else if(angleVal<100)
						{
							angle="00"+angle;				
						}
						else if(angleVal<1000)
						{
							angle="0"+angle;
						}

                        cmd += angle;

            			cmd += " -force";
                    }
