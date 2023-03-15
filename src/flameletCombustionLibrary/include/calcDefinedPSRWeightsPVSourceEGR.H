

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

    fullIndexes[exhaustGasRecirculation][0] = iegrPrev;
    fullIndexes[exhaustGasRecirculation][1] = iegrNext;
    
    fullIndexes[pressure][0] = ipPrev;
    fullIndexes[pressure][1] = ipNext;

    fullIndexes[mixtureFraction][0] = izPrev;
    fullIndexes[mixtureFraction][1] = izNext;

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
        activeCoord[i]
        ?
            (totalVolume *= mag(dataIntervals_[i][fullIndexes[i][0]] - dataIntervals_[i][fullIndexes[i][1]]))
            :
            (totalVolume *= 1.0);


/*
        if(activeCoord[i])
        {
            if(i == temperature && logTemperature_)
            {
                totalVolume *= mag(log(dataIntervals_[i][fullIndexes[i][0]]) - log(dataIntervals_[i][fullIndexes[i][1]]));
            }
            else
            {
                totalVolume *= mag(dataIntervals_[i][fullIndexes[i][0]] - dataIntervals_[i][fullIndexes[i][1]]);
            }
        }
*/
    }

//    Info << "totalVolume = " << totalVolume << endl;

//    Info << "8" << endl;
