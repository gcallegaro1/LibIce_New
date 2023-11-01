

    PtrList<labelList> fullIndexes(nDimensionsAS_);
    forAll(fullIndexes, i)
    {
        fullIndexes.set
        (
            i,
            new labelList(nDimensionsAS_, -1)
        );
    }


    fullIndexes[mixtureFraction1][0] = izPrev1;
    fullIndexes[mixtureFraction1][1] = izNext1;
    
    fullIndexes[mixtureFraction2][0] = izPrev2;
    fullIndexes[mixtureFraction2][1] = izNext2;    

    scalar totalVolume = 1;

    forAll(activeCoord, i)
    {
        activeCoord[i]
        ?
            (totalVolume *= mag(dataIntervalsAS_[i][fullIndexes[i][0]] - dataIntervalsAS_[i][fullIndexes[i][1]]))
            :
            (totalVolume *= 1.0);

    }
