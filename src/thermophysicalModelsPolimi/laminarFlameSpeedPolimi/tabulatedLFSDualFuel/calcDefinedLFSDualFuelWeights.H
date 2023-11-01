

    PtrList<labelList> fullIndexes(4);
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
    
    fullIndexes[temperature][0] = itPrev;
    fullIndexes[temperature][1] = itNext;

    fullIndexes[mixtureFraction1][0] = izPrev1;
    fullIndexes[mixtureFraction1][1] = izNext1;
    
    fullIndexes[mixtureFraction2][0] = izPrev2;
    fullIndexes[mixtureFraction2][1] = izNext2;    

    scalar totalVolume = 1;

    forAll(activeCoord, i)
    {
        activeCoord[i]
        ?
            (totalVolume *= mag(dataIntervals_[i][fullIndexes[i][0]] - dataIntervals_[i][fullIndexes[i][1]]))
            :
            (totalVolume *= 1.0);

    }
