Info << "Reconstructing ADF Fields" << endl;

label totalSize = cValues.size()*zValues.size()*tValues.size()*pValues.size()*ChiValues.size()*z2Values.size();

label zcSize = zValues.size() * cValues.size()* z2Values.size() * ChiValues.size();

forAll(fieldsToReconstruct, kk)
{

    Info << "reading field " << fieldsToReconstruct[kk] << endl;

    scalarIOList masterField
    (
        IOobject
        (
            fieldsToReconstruct[kk],
            runTime.constant(),
            runTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    Info << "decomposing " << fieldsToReconstruct[kk]  << endl;

    PtrList<scalarIOList> decomposedFields(nSubDomains);

    forAll(decomposedFields, np)
    {

        decomposedFields.set
        (
            np,
            new scalarIOList
            (
                IOobject
                (
                    fieldsToReconstruct[kk]+"-proc"+Foam::name(np),
                    runTime.constant(),
                    runTime,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                scalarField(procPIntervalsForInterpolation[np].size()*procTIntervalsForInterpolation[np].size()*zcSize)
            )
        );
    }

    label curIndex = 0;


    PtrList<labelList> globalPIndexes(nPressureLevels);
    PtrList<labelList> globalTIndexes(nTemperatureLevels);

    forAll(globalPIndexes, pi)
    {

        globalPIndexes.set
        (
            pi,
            new labelList(procPValuesForInterpolation[pi].size(), -1)
        );

        forAll(procPValuesForInterpolation[pi], ipp)
        {
            forAll(pValues, iipp)
            {
                if(procPValuesForInterpolation[pi][ipp] == pValues[iipp])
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
            new labelList(procTValuesForInterpolation[ti].size(), -1)
        );

        forAll(procTValuesForInterpolation[ti], itt)
        {
            forAll(tValues, iitt)
            {
                if(procTValuesForInterpolation[ti][itt] == tValues[iitt])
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

    boolList allCovered(masterField.size(), false);

    for(label pi = 0; pi < nPressureLevels; pi++)
    {
        forAll(procPValuesForInterpolation[pi], ipp)
        {
            scalar curPValue = procPValuesForInterpolation[pi][ipp];

            for(label ti = 0; ti < nTemperatureLevels; ti++)
            {

                forAll(procTValuesForInterpolation[ti], itt)
                {
                    scalar curtValue = procTValuesForInterpolation[ti][itt];

                    label localProc = processorAddressing[pi][ti];
                    label localStart = ipp*procTValuesForInterpolation[ti].size()*zcSize+itt*zcSize;
                    label localEnd = localStart+zcSize;

                    label globalPi = globalPIndexes[pi][ipp];
                    label globalTi = globalTIndexes[ti][itt];

                    label globalStart = globalPi*tValues.size()*zcSize+globalTi*zcSize;
                    label globalEnd = globalStart+zcSize;

                    for(label iproc = 0; iproc < globalEnd-globalStart; iproc++)
                    {
                        decomposedFields[localProc][localStart+iproc] =  masterField[globalStart+iproc];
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


    forAll(decomposedFields, np)
    {
        Info << "writing " <<  decomposedFields[np].name() << endl;
        decomposedFields[np].write();
    }
}


