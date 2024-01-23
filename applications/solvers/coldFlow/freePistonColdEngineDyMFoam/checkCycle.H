        scalar cycleDTComb = heatReleaseComb->combustionDuration();

        curVCyl = gSum(mesh.V());
        
        scalar dvCyl = curVCyl - vCylOld;

        cycleWork += 0.5*(p1Work + p0Work)*(V1Work - V0Work);
        
        if(dvCyl < 0.0 && dvCylOld > 0.0)
        {

            scalar cycleTime = runTime.value() - timeAtStartCycle;

            scalar tCycleStart = timeAtStartCycle;
            scalar tCycleEnd = runTime.value();
                                       
            Info << "Piston is at BDC, new cycle" << endl;
            Info << "Current cycle is : " << curCycle << endl;
            
            Info << "Cycle duration = " << cycleTime << " s" << endl;
            Info << "Cycle frequency = " << 1.0 / cycleTime << " Hz"  << endl;
            Info << "Cycle equivalent speed = " << 60.0 / cycleTime << " rpm" << endl;
            Info << "Cycle work = " << cycleWork/volFrac << endl;            
            Info << "Cycle power = " << cycleWork/volFrac/cycleTime << endl;            
                        
            timeAtStartCycle = runTime.value();
            heatReleaseComb->unsetIgnition(); 
            gasExchange->reset();
            ignitionSet = false;
            
            vCylMax = curVCyl;
            
            scalar cylDispl = vCylMax - vCylMin;
            
            vGSMin = runTime.VGasSpring();

            scalar CR = vCylMax/vCylMin;

            Info << "Compression ratio = " << CR <<  endl;
            Info << "Gas Spring Compression ratio = " << vGSMax/vGSMin <<  endl;

            
            cycleOut << curCycle << "\t"                    // 1    Cycle Number
            << cycleTime << "\t"                            // 2    Cycle Duration
            << 1.0 / cycleTime << "\t"                      // 3    Frequency
            <<  60.0 / cycleTime << "\t"                    // 4    Equivalent RPM
            << CR << "\t"                                   // 5    Engine Compression Ratio
            << vGSMax/vGSMin << "\t"                        // 6    Gas Spring CR
            <<  cycleWork/volFrac << "\t"                   // 7    Engine Work
            <<  cycleWork/volFrac/cycleTime << "\t"         // 8    Engine Power
            <<  cycleRoHR/volFrac << "\t"                   // 9    Heat released by combustion (cycle by cycle)
            <<  cycleWork/(cycleRoHR+SMALL) << "\t"                 // 10   Efficiency
            << cycleRoHR/(trapFuelMass+SMALL) << "\t"               // 11    ?
            << ignitionH << "\t"                            // 12    Ignition Position (from PistonHead)
            << cycleDTComb << "\t"                          // 13    Combustion Duration (cycle by cycle)
            << cycleRoHR/volFrac/cycleTime                  // 14    Power released by combustion (cycle by cycle)
            << endl;

            cyclePhasing << curCycle << "\t"                // 1        Cycle Number
            << tCycleStart << "\t"                          // 2        Cycle Starting Time
            << tCycleEnd << "\t"                            // 3        Cycle Ending Time
            << endl;

            vCylMin = GREAT;

            curCycle++;
            cycleWork = 0;
            cycleRoHR = 0;
            
            ignitionH = max(ignitionHMin, ignitionH-deltaHIgnition);

            theoAirMass = gasExchange->pOverT()/(gasProperties[airIndex].R())*(cylDispl);
            
            gasExchangeOut << curCycle << "\t"              // 1         
            << cylDispl << "\t"                             // 2         
            << trapAirMass << "\t"                          // 3
            << pumpAirMass << "\t"                          // 4
            << theoAirMass << "\t"                          // 5
            << trapAirMass/(theoAirMass+SMALL) << "\t"      // 6
            << pumpAirMass/(theoAirMass+SMALL) << "\t"      // 7
            << trapAirMass/(pumpAirMass+SMALL) << endl;     // 8
                        
            pumpAirMass = 0.0;
            
            label pistonPatchID = mesh.boundaryMesh().findPatchID("piston");
            scalar pistonPosition = -GREAT;
            scalar deckHeight = GREAT;

            if (pistonPatchID != -1)
            {
                if (mesh.boundary()[pistonPatchID].patch().localPoints().size())
                {
                    pistonPosition =
                        max(mesh.boundary()[pistonPatchID].patch().localPoints()).z();
                }
            }
            reduce(pistonPosition, maxOp<scalar>());
            
            gasRebPID.setControlValue(runTime.p0Gas(), pistonPosition);            

            Info << "CR = " << CR << ", vCylMax = " << vCylMax << ", vCylMin = " << vCylMin << endl;
            compRatioPID.setControlValue(ignitionH, CR);            
                                   
        }
        
        vCylOld = curVCyl;
        dvCylOld = dvCyl;
        

        if(vCylMin > curVCyl)
        {
            vCylMin = curVCyl;  
            vGSMax = runTime.VGasSpring();
        }      

