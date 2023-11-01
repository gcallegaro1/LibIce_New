    labelList pCoordinate(2);
    labelList tCoordinate(2);
    labelList z1Coordinate(2);
    labelList z2Coordinate(2);

    boolList activeCoord(nDimensions_, true);

    label npCoordinates = 2;
    pCoordinate[0] = ipPrev;
    pCoordinate[1] = ipNext;

    label ntCoordinates = 2;
    tCoordinate[0] = itPrev;
    tCoordinate[1] = itNext;
    
    label nZ1Coordinates = 2;
    z1Coordinate[0] = izPrev1;
    z1Coordinate[1] = izNext1;
    
    label nZ2Coordinates = 2;
    z2Coordinate[0] = izPrev2;
    z2Coordinate[1] = izNext2;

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
        nZ1Coordinates = 1;
        activeCoord[mixtureFraction1] = false;
    }
    if(izPrev2 == izNext2)
    {
        nZ2Coordinates = 1;
        activeCoord[mixtureFraction2] = false;
    }

    label tableIndexesSize = npCoordinates * ntCoordinates * nZ1Coordinates * nZ2Coordinates;

    PtrList<labelList> tableIndexes(tableIndexesSize);
    PtrList<labelList> oppositeIndexes(tableIndexesSize);

    forAll(tableIndexes, i)
    {

        tableIndexes.set
        (
            i,
            new labelList(4, -1)
        );

        oppositeIndexes.set
        (
            i,
            new labelList(4, -1)
        );

    }

    label curTableLabel = 0;

    for(label i = 0; i < npCoordinates; i++)
    {
        for(label j = 0; j < ntCoordinates; j++)
        {
            for(label k = 0; k < nZ1Coordinates; k++)
            {
                for(label w = 0; w < nZ2Coordinates; w++)
                {
                    tableIndexes[curTableLabel][pressure] = pCoordinate[i];
                    tableIndexes[curTableLabel][temperature] = tCoordinate[j];
                    tableIndexes[curTableLabel][mixtureFraction1] = z1Coordinate[k];
                    tableIndexes[curTableLabel][mixtureFraction2] = z2Coordinate[w];

                    label oppositep = 0; label oppositet = 0; label oppositez1 = 0; label oppositez2 = 0;

                    if(npCoordinates > 1)
                    {
                        i==0?oppositep = 1:oppositep = 0;
                    }
                    if(ntCoordinates > 1)
                    {
                        j==0?oppositet = 1:oppositet = 0;
                    }
                    if(nZ1Coordinates > 1)
                    {
                        k==0?oppositez1 = 1:oppositez1 = 0;
                    }
                    if(nZ2Coordinates > 1)
                    {
                        w==0?oppositez2 = 1:oppositez2 = 0;
                    }

                    oppositeIndexes[curTableLabel][pressure] = pCoordinate[oppositep];
                    oppositeIndexes[curTableLabel][temperature] = tCoordinate[oppositet];
                    oppositeIndexes[curTableLabel][mixtureFraction1] = z1Coordinate[oppositez1];
                    oppositeIndexes[curTableLabel][mixtureFraction2] = z2Coordinate[oppositez2];

                    curTableLabel++;
                }
            }
        }
    }
