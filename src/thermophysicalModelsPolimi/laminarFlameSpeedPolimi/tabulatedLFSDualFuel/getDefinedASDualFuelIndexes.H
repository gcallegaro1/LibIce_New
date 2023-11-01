    labelList z1Coordinate(2);
    labelList z2Coordinate(2);

    boolList activeCoord(nDimensionsAS_, true);

    label nZ1Coordinates = 2;
    z1Coordinate[0] = izPrev1;
    z1Coordinate[1] = izNext1;
    
    label nZ2Coordinates = 2;
    z2Coordinate[0] = izPrev2;
    z2Coordinate[1] = izNext2;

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

    label tableIndexesSize = nZ1Coordinates * nZ2Coordinates;

    PtrList<labelList> tableIndexes(tableIndexesSize);
    PtrList<labelList> oppositeIndexes(tableIndexesSize);

    forAll(tableIndexes, i)
    {

        tableIndexes.set
        (
            i,
            new labelList(nDimensionsAS_, -1)
        );

        oppositeIndexes.set
        (
            i,
            new labelList(nDimensionsAS_, -1)
        );

    }

    label curTableLabel = 0;

    for(label k = 0; k < nZ1Coordinates; k++)
    {
        for(label w = 0; w < nZ2Coordinates; w++)
        {
            tableIndexes[curTableLabel][mixtureFraction1] = z1Coordinate[k];
            tableIndexes[curTableLabel][mixtureFraction2] = z2Coordinate[w];

            label oppositez1 = 0; label oppositez2 = 0;

            if(nZ1Coordinates > 1)
            {
                k==0?oppositez1 = 1:oppositez1 = 0;
            }
            if(nZ2Coordinates > 1)
            {
                w==0?oppositez2 = 1:oppositez2 = 0;
            }

            oppositeIndexes[curTableLabel][mixtureFraction1] = z1Coordinate[oppositez1];
            oppositeIndexes[curTableLabel][mixtureFraction2] = z2Coordinate[oppositez2];

            curTableLabel++;
        }
    }
    
