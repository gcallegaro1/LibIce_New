                    if(parallelRun)
                    {
                        cmd += "cp init/0/cellMotionU ";
                        cmd += "case";
                        word angle = Foam::name(engineCycles.startTimes()[iMesh+1] + iCycle*720.0 );
                        word angleTime = angle;


                        scalar angleTimeVal = engineCycles.startTimes()[iMesh+1] + iCycle*720.0;
                        scalar angleVal = engineCycles.startTimes()[iMesh+1] + iCycle*720.0;
                        Info << "angleTime = " << angleTime << ", angle = " << angle << ", angleTimeVal = " << angleTimeVal << endl;                        
                        
//#                       include "getCaseName.H"


		 				if(angleVal<10)
						{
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


                        cmd += "/";
                        cmd += angleTime;

                    }
