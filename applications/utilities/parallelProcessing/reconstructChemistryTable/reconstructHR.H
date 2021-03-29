totalSize = cValues.size()*zValues.size()*tValues.size()*pValues.size();

Info << "cValues = " << cValues.size() << endl;
Info << "zValues = " << zValues.size() << endl;
Info << "tValues = " << tValues.size() << endl;
Info << "pValues = " << pValues.size() << endl;

scalar totalSizeScalar = cValues.size()*zValues.size()*tValues.size()*pValues.size();

Info << "totalSize = " << totalSize << ", totalSizeScalar = " << totalSizeScalar << endl;


forAll(fieldsToReconstruct, kk)
{

    Info << "reconstructing " << fieldsToReconstruct[kk]  << endl;
    reconstructedFields[kk].setSize(totalSize);

    PtrList<scalarIOList> localField(tableNames.size());

    forAll(localField, np)
    {

        const fileName HRCasePath = tableNames[np];

        Time HRrunTime
        (
            Time::controlDictName,
            args.rootPath(),
            HRCasePath
        );

        localField.set
        (
            np,
            new scalarIOList
            (
                IOobject
                (
                    fieldsToReconstruct[kk],
                    HRrunTime.constant(),
                    HRrunTime,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            )
        );
    }

    label curIndex = 0;

    label zcSize = zValues.size() * cValues.size();

    PtrList<labelList> globalPIndexes(nPressureLevels);
    PtrList<labelList> globalTIndexes(nTemperatureLevels);

    forAll(globalPIndexes, pi)
    {

        globalPIndexes.set
        (
            pi,
            new labelList(localpValues[pi].size(), -1)
        );

        forAll(localpValues[pi], ipp)
        {
            forAll(pValues, iipp)
            {
                if(localpValues[pi][ipp] == pValues[iipp])
                {
                    globalPIndexes[pi][ipp] = iipp;
                }
            }
        }

    }
    forAll(globalTIndexes, ti)
    {
        globalTIndexes.set
        (
            ti,
            new labelList(localtValues[ti].size(), -1)
        );

        forAll(localtValues[ti], itt)
        {
            forAll(tValues, iitt)
            {
                if(localtValues[ti][itt] == tValues[iitt])
                {
                    globalTIndexes[ti][itt] = iitt;
                }
            }
        }
    }

    PtrList<labelList> processorAddressing(nPressureLevels);
    forAll(processorAddressing, pri)
    {
        processorAddressing.set
        (
            pri,
            new labelList(nTemperatureLevels)
        );
    }

    label curProcIndex = 0;
    forAll(processorAddressing, pri)
    {
        forAll(processorAddressing[pri],tri)
        {
            processorAddressing[pri][tri] = curProcIndex;
            curProcIndex++;
        }
    }


    //Info << "globalTIndexes = " << globalTIndexes << endl;
    //Info << "globalPIndexes = " << globalPIndexes << endl;

    boolList allCovered(reconstructedFields[kk].size(), false);

    for(label pi = 0; pi < nPressureLevels; pi++)
    {
        forAll(localpValues[pi], ipp)
        {
            scalar curPValue = localpValues[pi][ipp];
            //Info << "plevel = " << pi << ", curPValue = " << curPValue << endl;

            for(label ti = 0; ti < nTemperatureLevels; ti++)
            {

                forAll(localtValues[ti], itt)
                {
                    scalar curtValue = localtValues[ti][itt];

                    label localProc = processorAddressing[pi][ti];
                    label localStart = ipp*localtValues[ti].size()*zcSize+itt*zcSize;
                    label localEnd = localStart+zcSize;

                    label globalPi = globalPIndexes[pi][ipp];
                    label globalTi = globalTIndexes[ti][itt];

                    label globalStart = globalPi*tValues.size()*zcSize+globalTi*zcSize;
                    label globalEnd = globalStart+zcSize;

                    for(label iproc = 0; iproc < globalEnd-globalStart; iproc++)
                    {
                        reconstructedFields[kk][globalStart+iproc] = localField[localProc][localStart+iproc];
                        allCovered[globalStart+iproc] = true;
                    }

                }

            }

        }
    }

    forAll(allCovered, alli)
    {
        if(!allCovered[alli])
        {
            FatalError
                << args.executable() << "position " << alli << " not covered in reconstruction"<< abort(FatalError);
        }
    }

/*
    for(label pi = 0; pi < nPressureLevels; pi++)
    {
        for(label ti = 0; ti < nTemperatureLevels; ti++)
        {

            forAll(localField[curProcIndex], jj)
            {
                reconstructedFields[kk][curIndex] = localField[curProcIndex][jj];
                curIndex++;
            }

            curProcIndex++;
        }
    }
*/
    OFstream dataStream(tablePath/fieldsToReconstruct[kk]);

    Info << "writing " << fieldsToReconstruct[kk]  << endl;
//    reconstructedFields[kk].writeData(dataStream);
    reconstructedFields[kk].write();

}


