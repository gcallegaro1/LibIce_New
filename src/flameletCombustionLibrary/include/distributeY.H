

    forAll(YProc, ns)
    {
        YProc.set
        (
            ns,
            new PtrList<PtrList<scalarField> > (Pstream::nProcs())
        );

        forAll(YProc[ns], masterProci)
        {
            YProc[ns].set
            (
                masterProci,
                new PtrList<scalarField> (Pstream::nProcs())
            );

            forAll(YProc[ns][masterProci], slaveProci)
            {
                YProc[ns][masterProci].set
                (
                    slaveProci,
                    new scalarField(0)
                );
            }
        }
    }

/*

    forAll(YoutputProc, ns)
    {
        YoutputProc.set
        (
            ns,
            new PtrList<PtrList<scalarField> > (Pstream::nProcs())
        );

        forAll(YoutputProc[ns], masterProci)
        {
            YoutputProc[ns].set
            (
                masterProci,
                new PtrList<scalarField> (Pstream::nProcs())
            );

            forAll(YoutputProc[ns][masterProci], slaveProci)
            {
                YoutputProc[ns][masterProci].set
                (
                    slaveProci,
                    new scalarField(0)
                );
            }
        }
    }
*/

    forAll(Z, celli)
    {

        label masterIndex = Pstream::myProcNo();
        label curProcIndex = cellsToProc[celli];

        forAll(YProc, ns)
        {
            label curSize = YProc[ns][masterIndex][curProcIndex].size();
            YProc[ns][masterIndex][curProcIndex].setSize(curSize+1);
            YProc[ns][masterIndex][curProcIndex][curSize] = Y[ns][celli];
        }

/*
        forAll(YoutputProc, ns)
        {
            label curSize = YoutputProc[ns][masterIndex][curProcIndex].size();
            YoutputProc[ns][masterIndex][curProcIndex].setSize(curSize+1);
            YoutputProc[ns][masterIndex][curProcIndex][curSize] = Youtput[ns][celli];
        }
*/
    }


    for(label curProc = 0; curProc < Pstream::nProcs(); curProc++)
    {
        if(curProc != Pstream::myProcNo())
        {
            OPstream zOut(Pstream::commsTypes::blocking, curProc);

            forAll(Y, ns)
            {
                zOut << YProc[ns][Pstream::myProcNo()][curProc];
            }

/*
            forAll(Youtput, ns)
            {
                zOut << YoutputProc[ns][Pstream::myProcNo()][curProc];
            }
*/
        }
    }


    for(label curProc = 0; curProc < Pstream::nProcs(); curProc++)
    {
        if(curProc != Pstream::myProcNo())
        {
            IPstream fromzOut(Pstream::commsTypes::blocking, curProc);

            PtrList<scalarField> YFrom(Y.size());

            forAll(YFrom, ns)
            {
                YFrom.set
                (
                    ns,
                    new scalarField(fromzOut)
                );
            }

            forAll(YProc, ns)
            {
                YProc[ns][Pstream::myProcNo()][curProc] = YFrom[ns];
            }

/*
            PtrList<scalarField> YoutputFrom(Youtput.size());

            forAll(YoutputFrom, ns)
            {
                YoutputFrom.set
                (
                    ns,
                    new scalarField(fromzOut)
                );
            }

            forAll(YoutputProc, ns)
            {
                YoutputProc[ns][curProc][Pstream::myProcNo()] = YoutputFrom[ns];
            }
*/

        }
    }
