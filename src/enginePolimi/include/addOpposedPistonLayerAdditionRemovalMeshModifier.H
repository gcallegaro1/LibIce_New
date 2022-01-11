    // Add piston 1 layer addition/removal
    if (piston1().patch1ID().active())
    {

        Info << "Adding a layer addition/removal mesh modifier to piston 1" << endl;
    
        topoChanger_.setSize(nMods+1);
         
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
        Info << "piston1Layer" << endl;
        Info << nMods << endl;            
    }
    // Add piston 2 layer addition/removal
    if (piston2().patch2ID().active())
    {

        Info << "Adding a layer addition/removal mesh modifier to piston 2" << endl;
    
        topoChanger_.setSize(nMods+1);
         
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
        Info << "piston2Layer" << endl;
        Info << nMods << endl;            
    }
