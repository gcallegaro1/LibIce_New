// use tetrahedral decomposition of the engine mesh

{

    Info << "setting valve motion b.c." << endl;

    volVectorField& motionU = motionSolver_.cellMotionU();
    pointVectorField& pointMotionU = motionSolver_.pointMotionU();

    volVectorField::Boundary& bmotionU = motionU.boundaryFieldRef();
    pointVectorField::Boundary& bpointMotionU = pointMotionU.boundaryFieldRef();

    // Set valve velocity
    forAll (valves_, valveI)
    {

        Info << "Valve n. " << valveI + 1 << " velocity = " <<  valves_[valveI].curVelocity() << endl;

        vector valveVel =
            valves_[valveI].curVelocity()*valves_[valveI].cs().R().e3();

        // If valve is present in geometry, set the motion
        if (valves_[valveI].bottomPatchID().active())
        {
            // Bottom of the valve moves with given velocity
            bmotionU[valves_[valveI].bottomPatchID().index()] ==
                valveVel;
            bpointMotionU[valves_[valveI].bottomPatchID().index()] ==
                valveVel;

//            if (debug)
            {
                Info<< "Valve " << valveI << " lift: "
                    << valves_[valveI].curLift()
                    << " velocity: " << valves_[valveI].curVelocity()
                    << endl;
            }
        }

        if (valves_[valveI].poppetPatchID().active())
        {

            // Top of the valve does not move
            bmotionU[valves_[valveI].poppetPatchID().index()] ==
                valveVel;
            bpointMotionU[valves_[valveI].poppetPatchID().index()] ==
                valveVel;
        }

        if (valves_[valveI].sidePatchID().active())
        {
            // Top of the valve does not move
            bmotionU[valves_[valveI].sidePatchID().index()] ==
                valveVel;
            bpointMotionU[valves_[valveI].sidePatchID().index()] ==
                valveVel;
        }

    }
//  Setting the boundary position

    {
        label cylinderHeadIndex = boundaryMesh().findPatchID(cylinderHeadName_);

        // Top of the valve does not move
        bmotionU[cylinderHeadIndex] ==
            vector::zero;
        bpointMotionU[cylinderHeadIndex] ==
            vector::zero;
    }

    Info << "valve motion boundary conditions set" << endl;

}
