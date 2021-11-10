        freePistonOut << runTime.timeName()                 // 1
            << "\t" << -runTime.actualPistonPosition()      // 2
            << "\t" << runTime.pistonHeadDistance()         // 3
            << "\t" << runTime.VGasSpring()                 // 4
            << "\t" << gSum(mesh.V())/volFrac               // 5
            << "\t" << ignitionH                            // 6
            << "\t" << runTime.pGasSpring()                 // 7
            << endl;



    cylWorkOut << runTime.timeName()                 // 1
            << "\t" << cycleWork/volFrac      // 2
            << endl;
        //freePistonOut << runTime.timeName() << "\t" << cCR.rpm() << endl;


    
