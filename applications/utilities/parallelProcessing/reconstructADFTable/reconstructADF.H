Info << "Reconstructing ADF Fields" << endl;

totalSize = cValues.size()*zValues.size()*tValues.size()*pValues.size()*ChiValues.size()*z2Values.size();

scalar totalSizeScalar = cValues.size()*zValues.size()*tValues.size()*pValues.size()*ChiValues.size()*z2Values.size();

forAll(fieldsToReconstruct, kk)
{

    Info << "reconstructing " << fieldsToReconstruct[kk]  << endl;
    reconstructedFields[kk].setSize(totalSize);

    PtrList<scalarIOList> localField(tableNames.size());

    forAll(localField, np)
    {

        const fileName ADFCasePath = tableNames[np];

        Time ADFrunTime
        (
            Time::controlDictName,
            args.rootPath(),
            ADFCasePath
        );

        localField.set
        (
            np,
            new scalarIOList
            (
                IOobject
                (
                    fieldsToReconstruct[kk],
                    ADFrunTime.constant(),
                    ADFrunTime,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            )
        );
        
        Info << "processor " << np << ", field: " <<  tableNames[np] << ", max = " << max(localField[np]) << ", min = " << min(localField[np]) << endl;
    }

    label curIndex = 0;

    label zcSize = zValues.size() * cValues.size()* z2Values.size() * ChiValues.size();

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

    boolList allCovered(reconstructedFields[kk].size(), false);

    for(label pi = 0; pi < nPressureLevels; pi++)
    {
        forAll(localpValues[pi], ipp)
        {
            scalar curPValue = localpValues[pi][ipp];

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

    OFstream dataStream(tablePath/fieldsToReconstruct[kk]);

    Info << "Field: " <<  fieldsToReconstruct[kk]  << ", max = " << max(reconstructedFields[kk]) << ", min = " << max(reconstructedFields[kk]) << endl;
    Info << "writing " << fieldsToReconstruct[kk]  << endl;
//    reconstructedFields[kk].writeData(dataStream);
    reconstructedFields[kk].write();

}


