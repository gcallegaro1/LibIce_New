//Info << "siamo nel calcPSRPDFWeights" << endl;

    //PtrList<labelList> fullIndexes(7);
    PtrList<labelList> fullIndexes(6);
    forAll(fullIndexes, i)
    {
        fullIndexes.set
        (
            i,
            new labelList(2, -1)
        );
    }

//    Info << "7" << endl;

    fullIndexes[pressure][0] = ipPrev;
    fullIndexes[pressure][1] = ipNext;

    fullIndexes[mixtureFraction][0] = izPrev;
    fullIndexes[mixtureFraction][1] = izNext;

    fullIndexes[progressVariable][0] = icPrev;
    fullIndexes[progressVariable][1] = icNext;

    fullIndexes[temperature][0] = itPrev;
    fullIndexes[temperature][1] = itNext;

    fullIndexes[segMF][0] = iz2Prev;
    fullIndexes[segMF][1] = iz2Next;

    //fullIndexes[segPV][0] = ic2Prev;
    //fullIndexes[segPV][1] = ic2Next;

    fullIndexes[scalarDiss][0] = iChiPrev;
    fullIndexes[scalarDiss][1] = iChiNext;

    scalar totalVolume = 1;

    forAll(activeCoord, i)
    {
        activeCoord[i]
        ?
            (totalVolume *= mag(dataIntervals_[i][fullIndexes[i][0]] - dataIntervals_[i][fullIndexes[i][1]]))
            :
            (totalVolume *= 1.0);


/*
        if(activeCoord[i])
        {

            label prev = fullIndexes[i][0];
            label next = fullIndexes[i][1];

            if(i == temperature && logTemperature_)
            {
                totalVolume *= mag(log(dataIntervals_[i][prev]) - log(dataIntervals_[i][next]));
            }
            else
            {
                totalVolume *= mag(dataIntervals_[i][prev] - dataIntervals_[i][next]);
            }

        }
*/
    }

 //   Info << "totalVolume = " << totalVolume << endl;

//    Info << "8" << endl;
