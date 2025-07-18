

    PtrList<labelList> fullIndexes(3);
    forAll(fullIndexes, i)
    {
        fullIndexes.set
        (
            i,
            new labelList(2, -1)
        );
    }


    fullIndexes[pressure][0] = ipPrev;
    fullIndexes[pressure][1] = ipNext;

    fullIndexes[mixtureFraction][0] = ieqvPrev;
    fullIndexes[mixtureFraction][1] = ieqvNext;

    fullIndexes[temperature][0] = itPrev;
    fullIndexes[temperature][1] = itNext;

    scalar totalVolume = 1;

    forAll(activeCoord, i)
    {
        activeCoord[i]
        ?
            (totalVolume *= mag(dataIntervals_[i][fullIndexes[i][0]] - dataIntervals_[i][fullIndexes[i][1]]))
            :
            (totalVolume *= 1.0);

    }
