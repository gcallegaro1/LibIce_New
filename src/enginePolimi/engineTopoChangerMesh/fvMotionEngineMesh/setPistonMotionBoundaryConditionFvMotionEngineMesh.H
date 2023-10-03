// use tetrahedral decomposition of the engine mesh

    vector pistonVel =
            piston().cs().R().e3()*engineTime_.pistonSpeed().value();

{

    Info << "setting the piston velocity" << endl;

    // Set piston velocity
    if (piston().patchID().active())
    {

        if (debug)
        {
            Info << "Piston velocity: " << pistonVel;
        }

        bmotionU[piston().patchID().index()] == pistonVel;
        bpointMotionU[piston().patchID().index()] == pistonVel;

    }


    if(moveLiner_)
    {
        Info << "Move liner true" << endl;

        #include "moveLinerAccordion.H"        
    }

    forAll(movingPistonPatches_, mpp)
    {
        label curPatchIndex = boundaryMesh().findPatchID(movingPistonPatches_[mpp]);

        if(curPatchIndex > -1)
        {
            bmotionU[curPatchIndex] == pistonVel;
            bpointMotionU[curPatchIndex] == pistonVel;
        }
    }


}
