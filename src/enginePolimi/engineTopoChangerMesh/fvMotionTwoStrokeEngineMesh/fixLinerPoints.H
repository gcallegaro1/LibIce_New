if(fixLinerPoints_)
{
    vector pistonCenter = piston().cs().origin();

    label linerIndex = boundaryMesh().findPatchID(linerName_);

    vectorField linerPoints =
        boundary()[linerIndex].patch().
        localPoints();

    vectorField linerPointsOrg(linerPoints.size()); 
    
    forAll(linerPointsOrg, pointi)
    {
        linerPointsOrg[pointi].x() =   linerPoints[pointi].x() - pistonCenter.x(); 
        linerPointsOrg[pointi].y() =   linerPoints[pointi].y() - pistonCenter.y(); 
        linerPointsOrg[pointi].z() =   linerPoints[pointi].z(); 
    }
    
    vectorField linerPointsBore(linerPointsOrg.size()); 
    
    forAll(linerPointsBore, pointi)
    {

        vector baseVec(linerPointsOrg[pointi].x(), linerPointsOrg[pointi].y(), 0.0);
        
        linerPointsBore[pointi].x() =   (baseVec/mag(baseVec)*bore_.value()/2).x();
        linerPointsBore[pointi].y() =   (baseVec/mag(baseVec)*bore_.value()/2).y(); 
        linerPointsBore[pointi].z() =   linerPoints[pointi].z(); 
    }
       
    vectorField deltaLinerPoints = linerPointsBore - linerPointsOrg;
      
    deltaLinerPoints /= engTime().deltaTValue();
    
    
    vectorField linerFaces =
            motionU.boundaryField()[linerIndex].patch().
            Cf();

    vectorField linerFacesOrg(linerFaces.size()); 
    
    forAll(linerFacesOrg, pointi)
    {
        linerFacesOrg[pointi].x() =   linerFaces[pointi].x() - pistonCenter.x(); 
        linerFacesOrg[pointi].y() =   linerFaces[pointi].y() - pistonCenter.y(); 
        linerFacesOrg[pointi].z() =   linerFaces[pointi].z(); 
    }
    
    vectorField linerFacesBore(linerFacesOrg.size()); 
    
    forAll(linerFacesBore, pointi)
    {

        vector baseVec(linerFacesOrg[pointi].x(), linerFacesOrg[pointi].y(), 0.0);
        
        linerFacesBore[pointi].x() =   (baseVec/mag(baseVec)*bore_.value()/2.0).x();
        linerFacesBore[pointi].y() =   (baseVec/mag(baseVec)*bore_.value()/2.0).y(); 
        linerFacesBore[pointi].z() =   linerFaces[pointi].z(); 
    }
       
    vectorField deltaLinerFaces = linerFacesBore - linerFacesOrg;
    Pout << "max deltaLinerFaces = " << max(mag(deltaLinerFaces)) << ", size = " << deltaLinerFaces.size() << endl;
      
    deltaLinerFaces /= engTime().deltaTValue();


/*
    vectorField linerFacesOrg = linerFaces - pistonCenter;
    
    vectorField linerFacesBore = bore_.value()*linerFacesOrg/(mag(linerPointsOrg)+SMALL);    

    vectorField deltaLinerFaces = linerFacesBore - linerFacesOrg;
    
    deltaLinerFaces /= engTime().deltaTValue();
*/

    bmotionU[linerIndex] == deltaLinerFaces; // * mag(pistonVel)/(max(mag(cellLinerVel))+SMALL);

    bpointMotionU[linerIndex] == deltaLinerPoints;

        
}
