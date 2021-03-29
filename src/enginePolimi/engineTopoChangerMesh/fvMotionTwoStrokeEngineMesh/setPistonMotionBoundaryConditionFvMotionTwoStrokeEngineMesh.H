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

        Info << "move liner true" << endl;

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

        maxLiner -= clearance_.value();

        minLiner += linerOffset_;

//      Pout << "minLiner = " << minLiner << endl;
//      Pout << "maxLiner = " << maxLiner << endl;

//      vectorField cellLinerVel = pistonVel * pos(maxLiner - linerFaceCentres) * (maxLiner - linerFaceCentres)/(maxLiner - minLiner);
//      vectorField pointLinerVel = pistonVel * pos(maxLiner - linerPoints) *  (maxLiner - linerPoints)/(maxLiner - minLiner);

        vectorField cellLinerVel = pistonVel *  (maxLiner - linerFaceCentres)/(maxLiner - minLiner);
        vectorField pointLinerVel = pistonVel * (maxLiner - linerPoints)/(maxLiner - minLiner);

        forAll(linerPoints, kk)
        {
//            if(linerPoints[kk] < pistonPosition())
            if(linerPoints[kk] < minLiner)
            {
                //Info << "IN liner points, z= " << linerPoints[kk] << ", piston position = " << pistonPosition() << endl;
                pointLinerVel[kk] = pistonVel;
            }
            if(linerPoints[kk] > maxLiner)
            {
                pointLinerVel[kk] = vector::zero;
            //    Info << "out liner points, z= " << linerPoints[kk] << ", piston position = " << pistonPosition() << endl;
            }
        }

        forAll(linerFaceCentres, kk)
        {
//            if(linerFaceCentres[kk] < pistonPosition())
            if(linerFaceCentres[kk] < minLiner)
            {
                //Info << "IN liner fc, z= " << linerFaceCentres[kk] << ", piston position = " << pistonPosition() << endl;
                cellLinerVel[kk] = pistonVel;
            }
            if(linerFaceCentres[kk] > maxLiner)
            {
                cellLinerVel[kk] = vector::zero;
            //    Info << "out liner points, z= " << linerPoints[kk] << ", piston position = " << pistonPosition() << endl;
            }
        }


//        Pout << "piston Vel = " << mag(pistonVel) << ", max cellLinerVel = " << max(mag(cellLinerVel)) << ", max pointLinerVel = " << max(mag(pointLinerVel)) << endl;

        bmotionU[linerIndex] == cellLinerVel; // * mag(pistonVel)/(max(mag(cellLinerVel))+SMALL);

//        Pout << "motionU.boundaryField()[linerIndex] = " << max(mag(motionU.boundaryField()[linerIndex])) << endl;

        bpointMotionU[linerIndex] == pointLinerVel;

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
