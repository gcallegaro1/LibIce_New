

    PtrList<labelList> fullIndexes(5);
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

    fullIndexes[mixtureFraction1][0] = izPrev1;
    fullIndexes[mixtureFraction1][1] = izNext1;

    fullIndexes[mixtureFraction2][0] = izPrev2;
    fullIndexes[mixtureFraction2][1] = izNext2;

    fullIndexes[progressVariable][0] = icPrev;
    fullIndexes[progressVariable][1] = icPrev;

/*
    if(!pvSourceFromTime_)
    {
        fullIndexes[progressVariable][1] = icNext;
    }
*/

    fullIndexes[temperature][0] = itPrev;
    fullIndexes[temperature][1] = itNext;

    scalar totalVolume = 1;

    forAll(activeCoord, i)
    {
        if(activeCoord[i])
        {

//            Info << "i = " << i << " is active" << endl;

            label prev = fullIndexes[i][0];
            label next = fullIndexes[i][1];

//            Info << "d0 = " << dataIntervals_[i][prev] << ", d1 = " << dataIntervals_[i][next] << endl;

            if(i == temperature && logTemperature_)
            {
                totalVolume *= mag(log(dataIntervals_[i][prev]) - log(dataIntervals_[i][next]));
            }
            else
            {
                totalVolume *= mag(dataIntervals_[i][prev] - dataIntervals_[i][next]);
            }

        }
    }

//    Info << "totalVolume = " << totalVolume << endl;

//    Info << "8" << endl;
