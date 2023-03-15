    labelList egrCoordinate(2);
    labelList pCoordinate(2);
    labelList tCoordinate(2);
    labelList zCoordinate(2);
    labelList cCoordinate(2);

    boolList activeCoord(nDimensions_, true);

//    Info << "2" << endl;

    label negrCoordinates = 2;
    egrCoordinate[0] = iegrPrev;
    egrCoordinate[1] = iegrNext;
    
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

    if(iegrPrev == iegrNext)
    {
        negrCoordinates = 1;
        activeCoord[exhaustGasRecirculation] = false;
    }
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
//    if(icPrev == icNext)
    if(pvSourceFromTime_)
    {
        ncCoordinates = 1;
        activeCoord[progressVariable] = false;
        cCoordinate[0] = icPrev;
        cCoordinate[1] = icPrev;
    }
    else
    {

        ncCoordinates = 1;
        activeCoord[progressVariable] = false;
        cCoordinate[0] = icPrev;
        cCoordinate[1] = icPrev;
    }

    label tableIndexesSize = negrCoordinates * npCoordinates * ntCoordinates * nzCoordinates * ncCoordinates;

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

    for(label m = 0; m < negrCoordinates; m++)
    {
        for(label i = 0; i < npCoordinates; i++)
        {
            for(label j = 0; j < ntCoordinates; j++)
            {
                for(label k = 0; k < nzCoordinates; k++)
                {
                    for(label l = 0; l < ncCoordinates; l++)
                    {
                        tableIndexes[curTableLabel][exhaustGasRecirculation] = egrCoordinate[m];
                        tableIndexes[curTableLabel][pressure] = pCoordinate[i];
                        tableIndexes[curTableLabel][temperature] = tCoordinate[j];
                        tableIndexes[curTableLabel][mixtureFraction] = zCoordinate[k];
                        tableIndexes[curTableLabel][progressVariable] = cCoordinate[l];

                        label oppositeegr = 0; label oppositep = 0; label oppositet = 0; label oppositez = 0; label oppositec = 0;

                        if(negrCoordinates > 1)
                        {

                            m==0?oppositeegr = 1:oppositeegr = 0;
    //                        if(i == 0) oppositep = 1;
    //                        if(i == 1) oppositep = 0;
                        }
                        if(npCoordinates > 1)
                        {

                            i==0?oppositep = 1:oppositep = 0;
    //                        if(i == 0) oppositep = 1;
    //                        if(i == 1) oppositep = 0;
                        }
                        if(ntCoordinates > 1)
                        {
                            j==0?oppositet = 1:oppositet = 0;
    //                        if(j == 0) oppositet = 1;
    //                        if(j == 1) oppositet = 0;
                        }
                        if(nzCoordinates > 1)
                        {
                            k==0?oppositez = 1:oppositez = 0;
    //                        if(k == 0) oppositez = 1;
    //                        if(k == 1) oppositez = 0;
                        }
                        if(ncCoordinates > 1)
                        {
                            l==0?oppositec = 1:oppositec = 0;
    //                        if(l == 0) oppositec = 1;
    //                        if(l == 1) oppositec = 0;
                        }

    /*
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
                        if(nzCoordinates > 1)
                        {
                            if(k == 0) oppositez = 1;
                            if(k == 1) oppositez = 0;
                        }
                        if(ncCoordinates > 1)
                        {
                            if(l == 0) oppositec = 1;
                            if(l == 1) oppositec = 0;
                        }
    */

                        oppositeIndexes[curTableLabel][exhaustGasRecirculation] = egrCoordinate[oppositeegr];
                        oppositeIndexes[curTableLabel][pressure] = pCoordinate[oppositep];
                        oppositeIndexes[curTableLabel][temperature] = tCoordinate[oppositet];
                        oppositeIndexes[curTableLabel][mixtureFraction] = zCoordinate[oppositez];
                        oppositeIndexes[curTableLabel][progressVariable] = cCoordinate[oppositec];

                        curTableLabel++;
                    }
                }
            }
        }
    }
