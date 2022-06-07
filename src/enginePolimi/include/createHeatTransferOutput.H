OFstream totHeatOut(path/"totHeat"+extension);
OFstream heatOut(path/"heat"+extension);

#ifdef _splitHeatTransfer
    wordList patchesForHeatTransfer(0);
  
    label nWallPatches = 0;
    
    forAll(mesh.boundary(), patchi)
    {
        if (typeid(mesh.boundary()[patchi]) == typeid(wallFvPatch))
        {
            nWallPatches++;
            patchesForHeatTransfer.setSize(nWallPatches);
            patchesForHeatTransfer[nWallPatches-1] = mesh.boundary()[patchi].name();
        }
    }

    mkDir(path/"heatTransfer");

    List<OFstream*> splitHeatOut(nWallPatches);

    forAll(splitHeatOut, kk)
    {
        splitHeatOut[kk] = new OFstream(path/"heatTransfer"/"heat."+patchesForHeatTransfer[kk]+extension);
    }            
#endif
