    // Add piston 1 and piston 2 layer addition/removal
    if (piston1().patchID().active() && piston2().patchID().active())
    {

        Info << "Adding a layer addition/removal mesh modifier to piston 1 and piston 2" << endl;
    
        topoChanger_.setSize(nMods+2);
         
        topoChanger_.set
        (
            nMods,
            new layerAdditionRemoval
            (
                "piston1Layer",
                nMods,
                topoChanger_,
                "piston1LayerFaces",
                piston1().minLayer(),
                piston1().maxLayer()
            )    
        );
        nMods++;
        
        topoChanger_.set
        (
            nMods,
            new layerAdditionRemoval
            (
                "piston2Layer",
                nMods,
                topoChanger_,
                "piston2LayerFaces",
                piston2().minLayer(),
                piston2().maxLayer()
            )    
        );
        nMods++;
        
        Info << "piston1Layer and piston2Layer done" << endl;
        Info << "nMods = " << nMods << endl;            
    }
    else
    {
        if (!piston1().patchID().active())
        {
            Info << "Piston 1 not found for layer addition/removal" << endl;
        }  
        else
        {
            Info << "Piston 2 not found for layer addition/removal" << endl;
        }  
    }
