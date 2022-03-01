
    labelList cellsToProc(p.size(), -1);

    whichADFProc(p, Tu, cellsToProc, procPValuesForInterpolation_, procTValuesForInterpolation_);

    forAll(ZProc, masterProci)
    {
        ZProc.set
        (
            masterProci,
            new PtrList<scalarField>(Pstream::nProcs())
        );

        forAll(ZProc[masterProci], slaveProci)
        {
            ZProc[masterProci].set
            (
                slaveProci,
                new scalarField(0)
            );
        }

        Z2Proc.set
        (
            masterProci,
            new PtrList<scalarField>(Pstream::nProcs())
        );

        forAll(Z2Proc[masterProci], slaveProci)
        {
            Z2Proc[masterProci].set
            (
                slaveProci,
                new scalarField(0)
            );
        }

        CProc.set
        (
            masterProci,
            new PtrList<scalarField>(Pstream::nProcs())
        );

        forAll(CProc[masterProci], slaveProci)
        {
            CProc[masterProci].set
            (
                slaveProci,
                new scalarField(0)
            );
        }

        C2Proc.set
        (
            masterProci,
            new PtrList<scalarField>(Pstream::nProcs())
        );

        forAll(C2Proc[masterProci], slaveProci)
        {
            C2Proc[masterProci].set
            (
                slaveProci,
                new scalarField(0)
            );
        }

        ChiProc.set
        (
            masterProci,
            new PtrList<scalarField>(Pstream::nProcs())
        );

        forAll(ChiProc[masterProci], slaveProci)
        {
            ChiProc[masterProci].set
            (
                slaveProci,
                new scalarField(0)
            );
        }

        TuProc.set
        (
            masterProci,
            new PtrList<scalarField>(Pstream::nProcs())
        );

        forAll(TuProc[masterProci], slaveProci)
        {
            TuProc[masterProci].set
            (
                slaveProci,
                new scalarField(0)
            );
        }

        pProc.set
        (
            masterProci,
            new PtrList<scalarField>(Pstream::nProcs())
        );

        forAll(pProc[masterProci], slaveProci)
        {
            pProc[masterProci].set
            (
                slaveProci,
                new scalarField(0)
            );
        }
    }

    PtrList<labelList> cellLabelsInProcs(Pstream::nProcs());

    forAll(cellLabelsInProcs, ci)
    {
        cellLabelsInProcs.set
        (
            ci,
            new labelList(0)
        );
    }

    forAll(Z, celli)
    {

        label masterIndex = Pstream::myProcNo();
        label curProcIndex = cellsToProc[celli];
        label curSize = ZProc[masterIndex][curProcIndex].size();

        cellLabelsInProcs[curProcIndex].setSize(curSize+1);
        cellLabelsInProcs[curProcIndex][curSize] = celli;

        ZProc[masterIndex][curProcIndex].setSize(curSize+1);
        ZProc[masterIndex][curProcIndex][curSize] = Z[celli];

        Z2Proc[masterIndex][curProcIndex].setSize(curSize+1);
        Z2Proc[masterIndex][curProcIndex][curSize] = Z2[celli];

        CProc[masterIndex][curProcIndex].setSize(curSize+1);
        CProc[masterIndex][curProcIndex][curSize] = C[celli];

        C2Proc[masterIndex][curProcIndex].setSize(curSize+1);
        C2Proc[masterIndex][curProcIndex][curSize] = C2[celli];

        ChiProc[masterIndex][curProcIndex].setSize(curSize+1);
        ChiProc[masterIndex][curProcIndex][curSize] = Chi[celli];

        TuProc[masterIndex][curProcIndex].setSize(curSize+1);
        TuProc[masterIndex][curProcIndex][curSize] = Tu[celli];

        pProc[masterIndex][curProcIndex].setSize(curSize+1);
        pProc[masterIndex][curProcIndex][curSize] = p[celli];

/*
        forAll(YProc, ns)
        {
            YProc[ns][masterIndex][curProcIndex].setSize(curSize+1);
            YProc[ns][masterIndex][curProcIndex][curSize] = Y[ns][celli];
        }

        forAll(YoutputProc, ns)
        {
            YoutputProc[ns][masterIndex][curProcIndex].setSize(curSize+1);
            YoutputProc[ns][masterIndex][curProcIndex][curSize] = Youtput[ns][celli];
        }
*/
    }

/*
    forAll(TuProc[Pstream::myProcNo()], slaveIndex)
    {
        if(TuProc[Pstream::myProcNo()][slaveIndex].size() > 0)
        {
            Pout << "PRE: TuProc[" << Pstream::myProcNo() << "][" << slaveIndex << "], size = " << TuProc[Pstream::myProcNo()][slaveIndex].size()
            << ", max = " << max(TuProc[Pstream::myProcNo()][slaveIndex]) << ", min = " << min(TuProc[Pstream::myProcNo()][slaveIndex])
            << ", tinterval max = " << max(tInterval_) << ", min = " << min(tInterval_) << endl;
        }
    }
*/

    for(label curProc = 0; curProc < Pstream::nProcs(); curProc++)
    {
        if(curProc != Pstream::myProcNo())
        {
            OPstream zOut(Pstream::commsTypes::blocking, curProc);
            zOut << ZProc[Pstream::myProcNo()][curProc];
            zOut << Z2Proc[Pstream::myProcNo()][curProc];
            zOut << CProc[Pstream::myProcNo()][curProc];
            zOut << C2Proc[Pstream::myProcNo()][curProc];
            zOut << ChiProc[Pstream::myProcNo()][curProc];
            zOut << TuProc[Pstream::myProcNo()][curProc];
            zOut << pProc[Pstream::myProcNo()][curProc];

/*
            forAll(Y, ns)
            {
                zOut << YProc[ns][Pstream::myProcNo()][curProc];
            }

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

            scalarField zFrom(fromzOut);
            scalarField z2From(fromzOut);
            scalarField cFrom(fromzOut);
            scalarField c2From(fromzOut);
            scalarField ChiFrom(fromzOut);
            scalarField TuFrom(fromzOut);
            scalarField pFrom(fromzOut);

/*
            ZProc[curProc][Pstream::myProcNo()] = zFrom;

            Z2Proc[curProc][Pstream::myProcNo()] = z2From;

            CProc[curProc][Pstream::myProcNo()] = cFrom;
            C2Proc[curProc][Pstream::myProcNo()] = c2From;

            ChiProc[curProc][Pstream::myProcNo()] = ChiFrom;
            TuProc[curProc][Pstream::myProcNo()] = TuFrom;
            pProc[curProc][Pstream::myProcNo()] = pFrom;
*/

            ZProc[Pstream::myProcNo()][curProc] = zFrom;

            Z2Proc[Pstream::myProcNo()][curProc] = z2From;

            CProc[Pstream::myProcNo()][curProc] = cFrom;
            C2Proc[Pstream::myProcNo()][curProc] = c2From;

            ChiProc[Pstream::myProcNo()][curProc] = ChiFrom;
            TuProc[Pstream::myProcNo()][curProc] = TuFrom;
            pProc[Pstream::myProcNo()][curProc] = pFrom;

/*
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
                YProc[ns][curProc][Pstream::myProcNo()] = YFrom[ns];
            }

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

/*
    forAll(TuProc[Pstream::myProcNo()], slaveIndex)
    {
        if(TuProc[Pstream::myProcNo()][slaveIndex].size() > 0)
        {
            Pout << "POST: TuProc[" << Pstream::myProcNo() << "][" << slaveIndex << "], size = " << TuProc[Pstream::myProcNo()][slaveIndex].size()
            << ", max = " << max(TuProc[Pstream::myProcNo()][slaveIndex]) << ", min = " << min(TuProc[Pstream::myProcNo()][slaveIndex])
            << ", tinterval max = " << max(tInterval_) << ", min = " << min(tInterval_) << endl;
        }
    }
*/

/*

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

        forAll(YoutputProc, ns)
        {
            label curSize = YoutputProc[ns][masterIndex][curProcIndex].size();
            YoutputProc[ns][masterIndex][curProcIndex].setSize(curSize+1);
            YoutputProc[ns][masterIndex][curProcIndex][curSize] = Youtput[ns][celli];
        }

    }


    for(label curProc = 0; curProc < Pstream::nProcs(); curProc++)
    {
        if(curProc != Pstream::myProcNo())
        {
            OPstream zOut(Pstream::blocking, curProc);

            forAll(Y, ns)
            {
                zOut << YProc[ns][Pstream::myProcNo()][curProc];
            }

            forAll(Youtput, ns)
            {
                zOut << YoutputProc[ns][Pstream::myProcNo()][curProc];
            }

        }
    }


    for(label curProc = 0; curProc < Pstream::nProcs(); curProc++)
    {
        if(curProc != Pstream::myProcNo())
        {
            IPstream fromzOut(Pstream::blocking, curProc);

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
                YProc[ns][curProc][Pstream::myProcNo()] = YFrom[ns];
            }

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

        }
    }
*/
