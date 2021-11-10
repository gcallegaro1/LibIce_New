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
            ignitionSet = false;
            
            vCylMax = curVCyl;
            
            scalar cylDispl = vCylMax - vCylMin;
            
            vGSMin = runTime.VGasSpring();

            Info << "Compression ratio = " << vCylMax/vCylMin <<  endl;
            Info << "Gas Spring Compression ratio = " << vGSMax/vGSMin <<  endl;
            
            cycleOut << curCycle << "\t"    // 1
            << cycleTime << "\t"            // 2
            << 1.0 / cycleTime << "\t"      // 3
            <<  60.0 / cycleTime << "\t"    // 4 
            << vCylMax/vCylMin << "\t"    // 5
            << vGSMax/vGSMin << "\t"    // 6
            <<  cycleWork/volFrac << "\t"           // 7 
            <<  cycleWork/volFrac/cycleTime << "\t"  // 8
            <<  cycleRoHR << "\t"  // 9
            <<  cycleWork/cycleRoHR << "\t"  // 10
            << cycleRoHR/trapFuelMass << "\t"
            << ignitionH 
            << endl;

            cyclePhasing << curCycle << "\t"    // 1
            << tCycleStart << "\t" 
            << tCycleEnd << "\t"
            << endl;

            vCylMin = GREAT;

            curCycle++;
            cycleWork = 0;
            cycleRoHR = 0;
            
            ignitionH = max(ignitionHMin, ignitionH-deltaHIgnition);

            theoAirMass = gasExchange->pOverT()/(gasProperties[airIndex].R())*(cylDispl);
            
            gasExchangeOut << curCycle << "\t"  //1
            << cylDispl << "\t"
            << trapAirMass << "\t"
            << pumpAirMass << "\t" 
            << theoAirMass << "\t"
            << trapAirMass/(theoAirMass+SMALL) << "\t"
            << pumpAirMass/(theoAirMass+SMALL) << "\t"
            << trapAirMass/(pumpAirMass+SMALL) << endl;
                        
            pumpAirMass = 0.0;
                                   
        }
        
        vCylOld = curVCyl;
        dvCylOld = dvCyl;
        

        if(vCylMin > curVCyl)
        {
            vCylMin = curVCyl;  
            vGSMax = runTime.VGasSpring();
        }      

