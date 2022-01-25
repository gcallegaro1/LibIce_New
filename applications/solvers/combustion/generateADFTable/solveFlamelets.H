    for(label nf = 0; nf < nFlamelets; nf++)
    {
    
        //Z.internalField() = zMaxForChi;
        forAll (Z, celli)
        {
            Z[celli] = zMaxForChi;
        }
        Z.correctBoundaryConditions(); 
        
        if(firstChi)
        {
            flamelets[nf]().updateMixingFieldDistribution(curChi, GREAT);
            firstChi = false;
        }
        flamelets[nf]().evolveRegion();

    }

