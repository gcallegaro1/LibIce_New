                    {
//                        cmd += "engineMapFields ";
                        cmd += fieldMapperName;
                        cmd += " ";
                        cmd += "case";
                        word angle = Foam::name(engineCycles.startTimes()[iMesh] + iCycle*720.0);
#                       include "getCaseName.H"
                        cmd += " -sourceTime ";
                        cmd += Foam::name(engineCycles.endTimes()[iMesh] + iCycle*720.0);
                        cmd += " -case ";
                        cmd += "case";

                        angle = Foam::name(engineCycles.endTimes()[iMesh] + iCycle*720.0);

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

                        if(forceLagrangianInMapping)
                        {
                            cmd += " -forceLagrangian";
                        }
                        
                        cmd += " -mapMethod "; 
                        cmd += mapMethod;
                                                
                    }
