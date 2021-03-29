vectorField ptsPrechamber(0);

label curPointLevel = 0;

List<labelList> pointLevels(1);
pointLevels.setSize(1);

ptsPrechamber.append(vector(0, 0, z0));

pointLevels[curPointLevel].append(0);

label curPoint = 0;
label curGlobalPoint = 1;

label indexAtAverage = 0;
label curLocalPoint = 0;

for(label i=0; i<nRotPoints; i++)
{
//    if(i != 4)
    {
        ptsPrechamber.append(vector(pointsd0x[curLocalPoint], pointsd0y[curLocalPoint], z0));
        curLocalPoint = curLocalPoint+1;
    }
//    else
//    {
//        ptsPrechamber.append(vector(0,0,0));
//        indexAtAverage = curGlobalPoint;
//    }
    pointLevels[curPointLevel].append(curGlobalPoint);
    curGlobalPoint = curGlobalPoint + 1;
}


//ptsPrechamber[indexAtAverage] = 0.5 * (ptsPrechamber[indexAtAverage-1] + ptsPrechamber[indexAtAverage+1]);
//Info << "indexAtAverage = " << indexAtAverage << ", ptsPrechamber[indexAtAverage] = " << ptsPrechamber[indexAtAverage] << endl;

indexAtAverage = 0;
curLocalPoint = 0;

for(label i=0; i<nRotPoints; i++)
{
//    if(i != 4)
    {
        ptsPrechamber.append(vector(pointsd1x[curLocalPoint], pointsd1y[curLocalPoint], z0));
        curLocalPoint = curLocalPoint+1;
    }
//    else
//    {
//        ptsPrechamber.append(vector(0,0,0));
//        indexAtAverage = curGlobalPoint;
//    }
    pointLevels[curPointLevel].append(curGlobalPoint);
    curGlobalPoint = curGlobalPoint + 1;
}

//ptsPrechamber[indexAtAverage] = 0.5 * (ptsPrechamber[indexAtAverage-1] + ptsPrechamber[indexAtAverage+1]);
//Info << "indexAtAverage = " << indexAtAverage << ", ptsPrechamber[indexAtAverage] = " << ptsPrechamber[indexAtAverage] << endl;

indexAtAverage = 0;
curLocalPoint = 0;

for(label i=0; i<nRotPoints; i++)
{
//    if(i != 4)
    {
        ptsPrechamber.append(vector(pointsd2x[curLocalPoint], pointsd2y[curLocalPoint], z0 - delta));
        curLocalPoint = curLocalPoint+1;
    }
//    else
//    {
//        ptsPrechamber.append(vector::zero);
//        indexAtAverage = curGlobalPoint;
//    }
    pointLevels[curPointLevel].append(curGlobalPoint);
    curGlobalPoint = curGlobalPoint + 1;
}

//ptsPrechamber[indexAtAverage] = 0.5 * (ptsPrechamber[indexAtAverage-1] + ptsPrechamber[indexAtAverage+1]);
//Info << "indexAtAverage = " << indexAtAverage << ", ptsPrechamber[indexAtAverage] = " << ptsPrechamber[indexAtAverage] << endl;



// change point level


label curOldPoint = 0;

ptsPrechamber.append(vector(0,0,ptsPrechamber[curOldPoint][2]+thck));
pointLevels.setSize(pointLevels.size()+1);
curPointLevel = curPointLevel + 1;
//curGlobalPoint = curGlobalPoint + 1;
pointLevels[curPointLevel].append(curGlobalPoint);
curGlobalPoint = curGlobalPoint + 1;


curOldPoint = 1;
indexAtAverage = 0;
curLocalPoint = 0;

for(label i=0; i<nRotPoints; i++)
{
//    if(i != 4)
    {
        ptsPrechamber.append(vector(pointsd0x[curLocalPoint], pointsd0y[curLocalPoint], ptsPrechamber[curOldPoint][2]+thck));
        curLocalPoint = curLocalPoint+1;
    }
//    else
//    {
//        ptsPrechamber.append(vector::zero);
//        indexAtAverage = curGlobalPoint;
//    }
    pointLevels[curPointLevel].append(curGlobalPoint);
    curGlobalPoint = curGlobalPoint + 1;
    curOldPoint = curOldPoint+1;
}
//ptsPrechamber[indexAtAverage] = 0.5 * (ptsPrechamber[indexAtAverage-1] + ptsPrechamber[indexAtAverage+1]);

//Info << "indexAtAverage = " << indexAtAverage << ", ptsPrechamber[indexAtAverage] = " << ptsPrechamber[indexAtAverage] << endl;

indexAtAverage = 0;
curLocalPoint = 0;

for(label i=0; i<nRotPoints; i++)
{

//    if(i != 4)
    {
        ptsPrechamber.append(vector(pointsd1xDelta[curLocalPoint], pointsd1yDelta[curLocalPoint], ptsPrechamber[curOldPoint][2]+thck));
        curLocalPoint = curLocalPoint+1;
    }
//    else
//    {
//        ptsPrechamber.append(vector::zero);
//        indexAtAverage = curGlobalPoint;
//    }

    pointLevels[curPointLevel].append(curGlobalPoint);

    curGlobalPoint = curGlobalPoint + 1;
    curOldPoint = curOldPoint+1;


}

//ptsPrechamber[indexAtAverage] = 0.5 * (ptsPrechamber[indexAtAverage-1] + ptsPrechamber[indexAtAverage+1]);
//Info << "indexAtAverage = " << indexAtAverage << ", ptsPrechamber[indexAtAverage] = " << ptsPrechamber[indexAtAverage] << endl;

indexAtAverage = 0;
curLocalPoint = 0;

for(label i=0; i<nRotPoints; i++)
{

//    if(i != 4)
    {
        ptsPrechamber.append(vector(pointsd2xDelta[curLocalPoint], pointsd2yDelta[curLocalPoint], ptsPrechamber[curOldPoint][2]+thck));
        curLocalPoint = curLocalPoint+1;
    }
//    else
//    {
//        ptsPrechamber.append(vector::zero);
//        indexAtAverage = curGlobalPoint;
//    }

    pointLevels[curPointLevel].append(curGlobalPoint);

    curGlobalPoint = curGlobalPoint + 1;
    curOldPoint = curOldPoint+1;

}

//ptsPrechamber[indexAtAverage] = 0.5 * (ptsPrechamber[indexAtAverage-1] + ptsPrechamber[indexAtAverage+1]);

// last level in prechamber

curOldPoint = 0;

ptsPrechamber.append(vector(0,0,z2));

curPointLevel = curPointLevel + 1;
pointLevels.setSize(pointLevels.size()+1);
pointLevels[curPointLevel].append(curGlobalPoint);
curGlobalPoint = curGlobalPoint + 1;

curOldPoint = 1;
indexAtAverage = 0;
curLocalPoint = 0;


for(label i=0; i<nRotPoints; i++)
{

//    if(i != 4)
    {
        ptsPrechamber.append(vector(pointsd0Topx[curLocalPoint], pointsd0Topy[curLocalPoint], z2));
        curLocalPoint = curLocalPoint+1;
    }
//    else
//    {
//        ptsPrechamber.append(vector::zero);
//        indexAtAverage = curGlobalPoint;
//    }

    pointLevels[curPointLevel].append(curGlobalPoint);

    curGlobalPoint = curGlobalPoint + 1;
    curOldPoint = curOldPoint+1;


}

//ptsPrechamber[indexAtAverage] = 0.5 * (ptsPrechamber[indexAtAverage-1] + ptsPrechamber[indexAtAverage+1]);


indexAtAverage = 0;
curLocalPoint = 0;

for(label i=0; i<nRotPoints; i++)
{

//    if(i != 4)
    {
        ptsPrechamber.append(vector(pointsd1Topx[curLocalPoint], pointsd1Topy[curLocalPoint], z2));
        curLocalPoint = curLocalPoint+1;
    }
//    else
//    {
//        ptsPrechamber.append(vector::zero);
//        indexAtAverage = curGlobalPoint;
//    }

    pointLevels[curPointLevel].append(curGlobalPoint);

    curGlobalPoint = curGlobalPoint + 1;
    curOldPoint = curOldPoint+1;


}

//ptsPrechamber[indexAtAverage] = 0.5 * (ptsPrechamber[indexAtAverage-1] + ptsPrechamber[indexAtAverage+1]);

indexAtAverage = 0;
curLocalPoint = 0;

for(label i=0; i<nRotPoints; i++)
{

//    if(i != 4)
    {
        ptsPrechamber.append(vector(pointsd2Topx[curLocalPoint], pointsd2Topy[curLocalPoint], z2));
        curLocalPoint = curLocalPoint+1;
    }
//    else
//    {
//        ptsPrechamber.append(vector::zero);
//        indexAtAverage = curGlobalPoint;
//    }

    pointLevels[curPointLevel].append(curGlobalPoint);

    curGlobalPoint = curGlobalPoint + 1;
    curOldPoint = curOldPoint+1;

}

//ptsPrechamber[indexAtAverage] = 0.5 * (ptsPrechamber[indexAtAverage-1] + ptsPrechamber[indexAtAverage+1]);

// piston level


curOldPoint = 0;

ptsPrechamber.append(vector(0,0,z3));

curPointLevel = curPointLevel + 1;
pointLevels.setSize(pointLevels.size()+1);
pointLevels[curPointLevel].append(curGlobalPoint);
curGlobalPoint = curGlobalPoint + 1;


curOldPoint = 1;
indexAtAverage = 0;
curLocalPoint = 0;


for(label i=0; i<nRotPoints; i++)
{
//    if(i != 4)
    {
        ptsPrechamber.append(vector(pointsd0x[curLocalPoint], pointsd0y[curLocalPoint], z3));
        curLocalPoint = curLocalPoint+1;
    }
//    else
//    {
//        ptsPrechamber.append(vector::zero);
//        indexAtAverage = curGlobalPoint;
//    }

    pointLevels[curPointLevel].append(curGlobalPoint);

    curGlobalPoint = curGlobalPoint + 1;
    curOldPoint = curOldPoint+1;

}

//ptsPrechamber[indexAtAverage] = 0.5 * (ptsPrechamber[indexAtAverage-1] + ptsPrechamber[indexAtAverage+1]);

indexAtAverage = 0;
curLocalPoint = 0;

for(label i=0; i<nRotPoints; i++)
{

//    if(i != 4)
    {
        ptsPrechamber.append(vector(pointsd1x[curLocalPoint], pointsd1y[curLocalPoint], z3));
        curLocalPoint = curLocalPoint+1;
    }
//    else
//    {
//        ptsPrechamber.append(vector::zero);
//        indexAtAverage = curGlobalPoint;
//    }

    pointLevels[curPointLevel].append(curGlobalPoint);

    curGlobalPoint = curGlobalPoint + 1;
    curOldPoint = curOldPoint+1;

}

//ptsPrechamber[indexAtAverage] = 0.5 * (ptsPrechamber[indexAtAverage-1] + ptsPrechamber[indexAtAverage+1]);

indexAtAverage = 0;
curLocalPoint = 0;

for(label i=0; i<nRotPoints; i++)
{

//    if(i != 4)
    {
        ptsPrechamber.append(vector(pointsd2x[curLocalPoint], pointsd2y[curLocalPoint], z3));
        curLocalPoint = curLocalPoint+1;
    }
//    else
//    {
//        ptsPrechamber.append(vector::zero);
//        indexAtAverage = curGlobalPoint;
//    }

    pointLevels[curPointLevel].append(curGlobalPoint);

    curGlobalPoint = curGlobalPoint + 1;
    curOldPoint = curOldPoint+1;
}

//ptsPrechamber[indexAtAverage] = 0.5 * (ptsPrechamber[indexAtAverage-1] + ptsPrechamber[indexAtAverage+1]);
