    // Add piston layer addition/removal
    if (piston().patchID().active())
    {

        Info << "Adding a layer addition/removal mesh modifier to the piston" << endl;
        
        if(piston().minMaxLayer() < SMALL || piston().maxMaxLayer() < SMALL)
        {
            FatalErrorIn("void Foam::pistonLayerGraded::addMeshModifiers()")
                << "values of minMaxLayer and maxMaxLayer cannot be zero"
                << abort(FatalError);            
        }    


        topoChanger_.setSize(nMods+1);
         
        topoChanger_.set
        (
            nMods,
            new gradingLayerAdditionRemoval
            (
                "pistonLayer",
                nMods,
                topoChanger_,
                "pistonLayerFaces",
                piston().minLayer(),
                piston().minMaxLayer(),
                piston().maxMaxLayer()
            )    
        );
        nMods++;
        Info << "pistonLayer" << endl;
        Info << nMods << endl;     

        if(engTime().engineDict().found("addDelta"))
        {
        
            scalar addDeltaValue = readScalar(engTime().engineDict().lookup("addDelta"));

            gradingLayerAdditionRemoval& pistonLayers =
            dynamicCast<gradingLayerAdditionRemoval>
            (
                topoChanger_[nMods]
            );
            
            pistonLayers.setAddDeltaValue(addDeltaValue);

        }
        
               
    }
