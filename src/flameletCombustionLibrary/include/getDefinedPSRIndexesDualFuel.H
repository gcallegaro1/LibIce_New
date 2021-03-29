    labelList pCoordinate(2);
    labelList tCoordinate(2);
    labelList zCoordinate1(2);
    labelList zCoordinate2(2);
    labelList cCoordinate(2);

    boolList activeCoord(nDimensions_, true);

//    Info << "2" << endl;

    label npCoordinates = 2;
    pCoordinate[0] = ipPrev;
    pCoordinate[1] = ipNext;

    label ntCoordinates = 2;
    tCoordinate[0] = itPrev;
    tCoordinate[1] = itNext;

    label nzCoordinates1 = 2;
    zCoordinate1[0] = izPrev1;
    zCoordinate1[1] = izNext1;

    label nzCoordinates2 = 2;
    zCoordinate2[0] = izPrev2;
    zCoordinate2[1] = izNext2;
    

    label ncCoordinates = 2;
    cCoordinate[0] = icPrev;
    cCoordinate[1] = icNext;

    if(ipPrev == ipNext)
    {
        npCoordinates = 1;
        activeCoord[pressure] = false;
    }
    if(itPrev == itNext)
    {
        ntCoordinates = 1;
        activeCoord[temperature] = false;
    }
    if(izPrev1 == izNext1)
    {
        nzCoordinates1 = 1;
        activeCoord[mixtureFraction1] = false;
    }
    if(izPrev2 == izNext2)
    {
        nzCoordinates2 = 1;
        activeCoord[mixtureFraction2] = false;
    }
    if(icPrev == icNext)
    {
        ncCoordinates = 1;
        activeCoord[progressVariable] = false;
    }


//    Info    << "npCoordinates = " << npCoordinates
//            << ", ntCoordinates = " << ntCoordinates
//            << ", nzCoordinates = " << nzCoordinates
//            << ", ncCoordinates = " << ncCoordinates << endl;

//    Info << "3" << endl;


    label tableIndexesSize = npCoordinates * ntCoordinates * nzCoordinates1 * nzCoordinates2 * ncCoordinates;
//    Info << "table size = " << tableIndexesSize << endl;

    PtrList<labelList> tableIndexes(tableIndexesSize);
    PtrList<labelList> oppositeIndexes(tableIndexesSize);

    forAll(tableIndexes, i)
    {

        tableIndexes.set
        (
            i,
            new labelList(5, -1)
        );

        oppositeIndexes.set
        (
            i,
            new labelList(5, -1)
        );

    }

//    Info << "5" << endl;

    label curTableLabel = 0;

    for(label i = 0; i < npCoordinates; i++)
    {
        for(label j = 0; j < ntCoordinates; j++)
        {
            for(label k = 0; k < nzCoordinates1; k++)
            {
              for(label m = 0; m < nzCoordinates2; m++)
              {
               for(label l = 0; l < ncCoordinates; l++)
                {
                    tableIndexes[curTableLabel][pressure] = pCoordinate[i];
                    tableIndexes[curTableLabel][temperature] = tCoordinate[j];
                    tableIndexes[curTableLabel][mixtureFraction1] = zCoordinate1[k];
                    tableIndexes[curTableLabel][mixtureFraction2] = zCoordinate2[m];
                    tableIndexes[curTableLabel][progressVariable] = cCoordinate[l];

                    label oppositep = 0; label oppositet = 0; label oppositezFuel1 = 0; label oppositezFuel2 = 0; label oppositec = 0;

                    if(npCoordinates > 1)
                    {
                        if(i == 0) oppositep = 1;
                        if(i == 1) oppositep = 0;
                    }
                    if(ntCoordinates > 1)
                    {
                        if(j == 0) oppositet = 1;
                        if(j == 1) oppositet = 0;
                    }
                    if(nzCoordinates1 > 1)
                    {
                        if(k == 0) oppositezFuel1 = 1;
                        if(k == 1) oppositezFuel1 = 0;
                    }
                    if(nzCoordinates2 > 1)
                    {
                        if(m == 0) oppositezFuel2 = 1;
                        if(m == 1) oppositezFuel2 = 0;
                    }
                    if(ncCoordinates > 1)
                    {
                        if(l == 0) oppositec = 1;
                        if(l == 1) oppositec = 0;
                    }

                    oppositeIndexes[curTableLabel][pressure] = pCoordinate[oppositep];
                    oppositeIndexes[curTableLabel][temperature] = tCoordinate[oppositet];
                    oppositeIndexes[curTableLabel][mixtureFraction1] = zCoordinate1[oppositezFuel1];
                    oppositeIndexes[curTableLabel][mixtureFraction2] = zCoordinate2[oppositezFuel2];
                    oppositeIndexes[curTableLabel][progressVariable] = cCoordinate[oppositec];

                    curTableLabel++;
                }
              }
            }
        }
    }

//    Info << "tableIndexes = " << tableIndexes << endl;
//    Info << "oppositeIndexes = " << oppositeIndexes << endl;

//    Info << "6" << endl;
