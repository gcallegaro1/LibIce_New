
scalar xMin = min(pistonBowlPoints).x();
scalar xMax = max(pistonBowlPoints).x();

scalar yMin = min(pistonBowlPoints).y();
scalar yMax = max(pistonBowlPoints).y();


Info << "xMin = " << xMin << endl;
Info << "xMax = " << xMax << endl;
Info << "yMin = " << yMin << endl;
Info << "yMax = " << yMax << endl;

scalar minYAtXMin = GREAT;
scalar XAtYMin = GREAT;

vectorField basePoints(basePts::END);

forAll(pistonBowlPoints, pointi)
{
    vector curPoint = pistonBowlPoints[pointi];

    if(curPoint.x() == xMin)
    {
        if(curPoint.y() < minYAtXMin)
        {
            minYAtXMin = curPoint.y();   
        } 
    }

    if(curPoint.y() == yMin)
    {
        XAtYMin = curPoint.x();   
    }
}

Info << "minYAtXMin = " << minYAtXMin << endl;
Info << "XAtYMin = " << XAtYMin << endl;

basePts[basePts::P0] = vector(xMin, minYAtXMin, 0);

scalar x1 = XAtYMin * (1.0 + CB);

scalar deltaDist = GREAT;
scalar x1Closest; y1Closest;

forAll(pistonBowlPoints, pointi)
{
    vector curPoint = pistonBowlPoints[pointi];
    scalar deltaX = mag(curPoint.x() - x1);
    if(deltaX < deltaDist)
    {
        
    }
    
}
