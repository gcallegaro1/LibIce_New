

    PtrList<labelList> fullIndexes(6);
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

    fullIndexes[mixtureFraction][0] = izPrev;
    fullIndexes[mixtureFraction][1] = izNext;

    fullIndexes[progressVariable][0] = icPrev;
    fullIndexes[progressVariable][1] = icPrev;

    fullIndexes[temperature][0] = itPrev;
    fullIndexes[temperature][1] = itNext;

    fullIndexes[segMF][0] = iz2Prev;
    fullIndexes[segMF][1] = iz2Next;

    fullIndexes[segPV][0] = ic2Prev;
    fullIndexes[segPV][1] = ic2Next;

    scalar totalVolume = 1;

    forAll(activeCoord, i)
    {
        if(activeCoord[i])
        {

            label prev = fullIndexes[i][0];
            label next = fullIndexes[i][1];

            if(i == temperature && logTemperature_)
            {
                totalVolume *= mag(log(dataIntervals[i][prev]) - log(dataIntervals[i][next]));
            }
            else
            {
                totalVolume *= mag(dataIntervals[i][prev] - dataIntervals[i][next]);
            }


        }
    }

