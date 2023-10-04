// * * * Impose the motion to the boundary points of the liner (and of all patches that needed to be hanlded in the same way)
// * * * if ports are coupled to the liner.

Info << "--> Ports are coupled to the liner: impose accordion motion to the boundary points of the liner." << endl;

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
    
    //- pointZone is needed to properly detect points to move -> need to create poinSet called linerPatchList[i]+"PointSet"
    label linerPointsID = pointZones().findZoneID(linerPatchName+"Points");
    const pointZone& linerPoints = pointZones()[linerPointsID];
    


    //- Detect max and min liner Z position   
    label linerIndex = boundaryMesh().findPatchID(linerPatchName);

    scalarField linerPointsZ =
        boundary()[linerIndex].patch().
        localPoints().component(vector::Z);

    scalar maxLiner = max(linerPointsZ);
    scalar minLiner = min(linerPointsZ);

    reduce(maxLiner, maxOp<scalar>());
    reduce(minLiner, minOp<scalar>());

    maxLiner -= clearance_.value();

    minLiner += linerOffset_;



    //- Detect points to move inside the previously evolved mesh and impose accordion motion
    forAll(newPoints, ii)
    {    
        forAll(linerPoints, kk)
        {
            label pointI = linerPoints[kk];
            
            if(ii == pointI)
            {                
                if(points()[pointI].z() < minLiner)
                {
                    newPoints[pointI].z() = 
                        points()[pointI].z() 
                        + 
                        engTime().pistonDisplacement().value();
                }
                else if(points()[pointI].z() > maxLiner)
                {           
                    newPoints[pointI].z() = 
                        points()[pointI].z() 
                        + 
                        0.0;
                }
                else
                {
                    newPoints[pointI].z() = 
                        points()[pointI].z() 
                        + 
                        ( engTime().pistonDisplacement().value() * (maxLiner - points()[pointI].z())/(maxLiner - minLiner) );
                }
            }
        }
    }
   
}

