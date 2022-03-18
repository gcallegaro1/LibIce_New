//Info << "siamo nel getPSRPDFIndexes" << endl;

    labelList pCoordinate(2);
    labelList tCoordinate(2);
    labelList zCoordinate(2);
    labelList cCoordinate(2);
    labelList z2Coordinate(2);
    //labelList c2Coordinate(2);
    labelList ChiCoordinate(2);

    boolList activeCoord(nDimensions_, true);

    label npCoordinates = 2;
    pCoordinate[0] = ipPrev;
    pCoordinate[1] = ipNext;

    label ntCoordinates = 2;
    tCoordinate[0] = itPrev;
    tCoordinate[1] = itNext;

    label nzCoordinates = 2;
    zCoordinate[0] = izPrev;
    zCoordinate[1] = izNext;

    label ncCoordinates = 2;
    cCoordinate[0] = icPrev;
    cCoordinate[1] = icNext;

    /*
    label nc2Coordinates = 2;
    c2Coordinate[0] = ic2Prev;
    c2Coordinate[1] = ic2Next;
    */

    label nz2Coordinates = 2;
    z2Coordinate[0] = iz2Prev;
    z2Coordinate[1] = iz2Next;

    label nChiCoordinates = 2;
    ChiCoordinate[0] = iChiPrev;
    ChiCoordinate[1] = iChiNext;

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
    if(izPrev == izNext)
    {
        nzCoordinates = 1;
        activeCoord[mixtureFraction] = false;
    }
    if(icPrev == icNext)
    {
        ncCoordinates = 1;
        activeCoord[progressVariable] = false;
    }
    if(iz2Prev == iz2Next)
    {
        nz2Coordinates = 1;
        activeCoord[segMF] = false;
    }
    /*
    if(ic2Prev == ic2Next)
    {
        nc2Coordinates = 1;
        activeCoord[segPV] = false;
    }
    */
    if(iChiPrev == iChiNext)
    {
        nChiCoordinates = 1;
        activeCoord[scalarDiss] = false;
    }

    label tableIndexesSize = npCoordinates * nChiCoordinates * ntCoordinates * nzCoordinates * ncCoordinates * nz2Coordinates; // * nc2Coordinates;

    PtrList<labelList> tableIndexes(tableIndexesSize);
    PtrList<labelList> oppositeIndexes(tableIndexesSize);

    forAll(tableIndexes, i)
    {
    
        /*
        tableIndexes.set
        (
            i,
            new labelList(7, -1)
        );

        oppositeIndexes.set
        (
            i,
            new labelList(7, -1)
        );
        */
        
        tableIndexes.set
        (
            i,
            new labelList(6, -1)
        );

        oppositeIndexes.set
        (
            i,
            new labelList(6, -1)
        );

    }

    label curTableLabel = 0;

    for(label i = 0; i < npCoordinates; i++)
    {
        for(label j = 0; j < ntCoordinates; j++)
        {
            for(label ok = 0; ok < nChiCoordinates; ok++)
            {
                for(label k = 0; k < nzCoordinates; k++)
                {
                    for(label l = 0; l < ncCoordinates; l++)
                    {
                        for(label m = 0; m < nz2Coordinates; m++)
                        {
                            //for(label n = 0; n < nc2Coordinates; n++)
                            {

                                tableIndexes[curTableLabel][pressure] = pCoordinate[i];
                                tableIndexes[curTableLabel][temperature] = tCoordinate[j];
                                tableIndexes[curTableLabel][mixtureFraction] = zCoordinate[k];
                                tableIndexes[curTableLabel][progressVariable] = cCoordinate[l];
                                tableIndexes[curTableLabel][scalarDiss] = ChiCoordinate[ok];
                                tableIndexes[curTableLabel][segMF] = z2Coordinate[m];
                                //tableIndexes[curTableLabel][segPV] = c2Coordinate[n];

                                label oppositep = 0; label oppositet = 0; label oppositez = 0; label oppositec = 0;
                                label oppositez2 = 0; label oppositec2 = 0;
                                label oppositeChi = 0;

                                if(npCoordinates > 1)
                                {
                                    i==0?oppositep = 1:oppositep = 0;
                                    //if(i == 0) oppositep = 1;
                                    //if(i == 1) oppositep = 0;
                                }
                                if(ntCoordinates > 1)
                                {
                                    j==0?oppositet = 1:oppositet = 0;
                                    //if(j == 0) oppositet = 1;
                                    //if(j == 1) oppositet = 0;
                                }
                                if(nzCoordinates > 1)
                                {
                                    k==0?oppositez = 1:oppositez = 0;
                                    //if(k == 0) oppositez = 1;
                                    //if(k == 1) oppositez = 0;
                                }
                                if(ncCoordinates > 1)
                                {
                                    l==0?oppositec = 1:oppositec = 0;
                                    //if(l == 0) oppositec = 1;
                                    //if(l == 1) oppositec = 0;
                                }
                                if(nz2Coordinates > 1)
                                {
                                    m==0?oppositez2 = 1:oppositez2 = 0;
                                    //if(m == 0) oppositez2 = 1;
                                    //if(m == 1) oppositez2 = 0;
                                }
                                /*
                                if(nc2Coordinates > 1)
                                {
                                    n==0?oppositec2 = 1:oppositec2 = 0;
                                    //if(n == 0) oppositec2 = 1;
                                    //if(n == 1) oppositec2 = 0;
                                }
                                */
                                if(nChiCoordinates > 1)
                                {
                                    ok==0?oppositeChi = 1:oppositeChi = 0;
                                    //if(n == 0) oppositec2 = 1;
                                    //if(n == 1) oppositec2 = 0;
                                }

                                oppositeIndexes[curTableLabel][pressure] = pCoordinate[oppositep];
                                oppositeIndexes[curTableLabel][temperature] = tCoordinate[oppositet];
                                oppositeIndexes[curTableLabel][mixtureFraction] = zCoordinate[oppositez];
                                oppositeIndexes[curTableLabel][progressVariable] = cCoordinate[oppositec];
                                oppositeIndexes[curTableLabel][scalarDiss] = ChiCoordinate[oppositeChi];

                                oppositeIndexes[curTableLabel][segMF] = z2Coordinate[oppositez2];
                                //oppositeIndexes[curTableLabel][segPV] = c2Coordinate[oppositec2];

                                curTableLabel++;
                                
                            }
                        }
                    }
                }
            }
        }
    }
