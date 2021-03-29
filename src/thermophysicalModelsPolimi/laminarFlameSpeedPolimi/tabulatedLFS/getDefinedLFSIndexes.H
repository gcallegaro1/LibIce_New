    labelList pCoordinate(2);
    labelList tCoordinate(2);
    labelList eqvCoordinate(2);

    boolList activeCoord(nDimensions_, true);

    label npCoordinates = 2;
    pCoordinate[0] = ipPrev;
    pCoordinate[1] = ipNext;

    label ntCoordinates = 2;
    tCoordinate[0] = itPrev;
    tCoordinate[1] = itNext;

    label neqvCoordinates = 2;
    eqvCoordinate[0] = ieqvPrev;
    eqvCoordinate[1] = ieqvNext;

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
    if(ieqvPrev == ieqvNext)
    {
        neqvCoordinates = 1;
        activeCoord[mixtureFraction] = false;
    }

    label tableIndexesSize = npCoordinates * ntCoordinates * neqvCoordinates;

    PtrList<labelList> tableIndexes(tableIndexesSize);
    PtrList<labelList> oppositeIndexes(tableIndexesSize);

    forAll(tableIndexes, i)
    {

        tableIndexes.set
        (
            i,
            new labelList(3, -1)
        );

        oppositeIndexes.set
        (
            i,
            new labelList(3, -1)
        );

    }

    label curTableLabel = 0;

    for(label i = 0; i < npCoordinates; i++)
    {
        for(label j = 0; j < ntCoordinates; j++)
        {
            for(label k = 0; k < neqvCoordinates; k++)
            {
                tableIndexes[curTableLabel][pressure] = pCoordinate[i];
                tableIndexes[curTableLabel][temperature] = tCoordinate[j];
                tableIndexes[curTableLabel][mixtureFraction] = eqvCoordinate[k];

                label oppositep = 0; label oppositet = 0; label oppositez = 0;

                if(npCoordinates > 1)
                {
                    i==0?oppositep = 1:oppositep = 0;
                }
                if(ntCoordinates > 1)
                {
                    j==0?oppositet = 1:oppositet = 0;
                }
                if(neqvCoordinates > 1)
                {
                    k==0?oppositez = 1:oppositez = 0;
                }

                oppositeIndexes[curTableLabel][pressure] = pCoordinate[oppositep];
                oppositeIndexes[curTableLabel][temperature] = tCoordinate[oppositet];
                oppositeIndexes[curTableLabel][mixtureFraction] = eqvCoordinate[oppositez];

                curTableLabel++;
            }
        }
    }