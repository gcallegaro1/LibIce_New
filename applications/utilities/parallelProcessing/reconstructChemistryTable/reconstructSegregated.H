    wordList segregatedFieldsToReconstruct(0);

    {
        forAll(fieldsToReconstruct, kk)
        {

            bool toReconstruct = true;
            if(fieldsToReconstruct[kk] == "ITau")
            {
                toReconstruct = false;
            }
            if(fieldsToReconstruct[kk] == "tauDly")
            {
                toReconstruct = false;
            }

            if(toReconstruct)
            {
                label curSize = segregatedFieldsToReconstruct.size();
                segregatedFieldsToReconstruct.setSize(curSize+1);
                segregatedFieldsToReconstruct[curSize] = "segregated"+fieldsToReconstruct[kk];
                Info << fieldsToReconstruct[kk] << " to be reconstructed" << endl;
            }
        }
    }

    PtrList<scalarIOList> reconstructedSegregatedFields(segregatedFieldsToReconstruct.size());

    fileName tablePath = args.path();

    forAll(reconstructedSegregatedFields, kk)
    {

        reconstructedSegregatedFields.set
        (
            kk,
            new scalarIOList
            (
                IOobject
                (
                    segregatedFieldsToReconstruct[kk],
                    runTime.constant(),
                    runTime,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                scalarField(0)
            )
        );

    }

    label segregatedSize = totalSize*c2Values.size()*z2Values.size();

    forAll(segregatedFieldsToReconstruct, kk)
    {

        Info << "reconstructing " << segregatedFieldsToReconstruct[kk]  << endl;
        reconstructedSegregatedFields[kk].setSize(segregatedSize);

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
                        segregatedFieldsToReconstruct[kk],
                        HRrunTime.constant(),
                        HRrunTime,
                        IOobject::MUST_READ,
                        IOobject::NO_WRITE
                    )
                )
            );
        }


        label curIndex = 0;

        label zcz2c2Size = zValues.size() * cValues.size() * z2Values.size() * c2Values.size();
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

        boolList allCovered(reconstructedSegregatedFields[kk].size(), false);

        for(label pi = 0; pi < nPressureLevels; pi++)
        {
            forAll(localpValues[pi], ipp)
            {

                for(label ti = 0; ti < nTemperatureLevels; ti++)
                {

                    forAll(localtValues[ti], itt)
                    {

                        label localProc = processorAddressing[pi][ti];

                        label localStart = ipp*localtValues[ti].size()*zcz2c2Size+itt*zcz2c2Size;
                        label localEnd = localStart+zcz2c2Size;

                        label globalPi = globalPIndexes[pi][ipp];
                        label globalTi = globalTIndexes[ti][itt];

                        label globalStart = globalPi*tValues.size()*zcz2c2Size+globalTi*zcz2c2Size;
                        label globalEnd = globalStart+zcz2c2Size;

                        for(label iproc = 0; iproc < globalEnd-globalStart; iproc++)
                        {
                            reconstructedSegregatedFields[kk][globalStart+iproc] = localField[localProc][localStart+iproc];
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

        OFstream dataStream(tablePath/segregatedFieldsToReconstruct[kk]);

        Info << "writing " << segregatedFieldsToReconstruct[kk]  << endl;
        reconstructedSegregatedFields[kk].write();

    }

