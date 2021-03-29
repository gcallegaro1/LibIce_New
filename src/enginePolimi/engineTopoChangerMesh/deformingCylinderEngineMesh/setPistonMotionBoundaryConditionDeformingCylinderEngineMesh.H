// use tetrahedral decomposition of the engine mesh

    vector pistonVel =
            piston().cs().R().e3()*engineTime_.pistonSpeed().value();

{
    volVectorField& motionU = motionSolver_.cellMotionU();
    pointVectorField& pointMotionU = motionSolver_.pointMotionU();

    volVectorField::Boundary& bmotionU = motionU.boundaryFieldRef();
    pointVectorField::Boundary& bpointMotionU = pointMotionU.boundaryFieldRef();

    Info << "setting the piston velocity" << endl;

    // Set piston velocity
    if (piston().patchID().active())
    {

        if (debug)
        {
            Info << "Piston velocity: " << pistonVel;
        }

        //motionU.boundaryFieldRef()[piston().patchID().index()] == pistonVel;
        //pointMotionU.boundaryFieldRef()[piston().patchID().index()] == pistonVel;
        
        bmotionU[piston().patchID().index()] == pistonVel;
        bpointMotionU[piston().patchID().index()] == pistonVel;

    }

	label linerIndex = boundaryMesh().findPatchID(linerName_);					
	
    scalarField linerPoints =
    	boundary()[linerIndex].patch().
        localPoints().component(vector::Z);
		
    scalarField linerFaceCentres =
    	motionU.boundaryField()[linerIndex].patch().
        Cf().component(vector::Z);

	scalar maxLiner = max(linerPoints);
	scalar minLiner = min(linerPoints);
	
  	reduce(maxLiner, maxOp<scalar>());
  	reduce(minLiner, minOp<scalar>());
	
//	Pout << "minLiner = " << minLiner << endl;
//	Pout << "maxLiner = " << maxLiner << endl;
	
	vectorField cellLinerVel = pistonVel * (maxLiner - linerFaceCentres)/(maxLiner - minLiner);
	vectorField pointLinerVel = pistonVel * (maxLiner - linerPoints)/(maxLiner - minLiner);
	
	//motionU.boundaryFieldRef()[linerIndex] == cellLinerVel;		
	//pointMotionU.boundaryFieldRef()[linerIndex] == pointLinerVel;		

	bmotionU[linerIndex] == cellLinerVel;		
	bpointMotionU[linerIndex] == pointLinerVel;		

}
