// * * * Move boundary points of the liner and of all patches that needed to be hanlded in the same way

DynamicList<word> linerPatchList(0);


//- The liner will be always handled
linerPatchList.append(linerName_);


//- Check if additional patches needed to be hanlded in the same way
if(engTime().engineDict().found("addLinerNames"))
{
    linerPatchList.append(addLinerNames_);
    
    label totalLinerPatchList = linerPatchList.size();
    
    if(totalLinerPatchList > 1)
    {
        Info << "--> The following " << totalLinerPatchList-1 << " patches will be moved like the " << linerName_ << ": " << addLinerNames_ << endl;
    }
    else
    {
        Info << "--> 'addLinerNames' entry inside 'constant/engineGeometry' dictionary is empty!" << endl;
    }
}

forAll(linerPatchList, linerPatchI)
{
    word linerPatchName = linerPatchList[linerPatchI];
    
    Info << "Moving " << linerPatchName << " patch" << endl;

    label linerIndex = boundaryMesh().findPatchID(linerPatchName);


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

