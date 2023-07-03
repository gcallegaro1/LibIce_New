
        label totZZ2Size = zInterval.size() * z2Interval.size();

        PtrList<OFstream> rifDataFiles(totZZ2Size);
        PtrList<OFstream> rifTableFiles(totZZ2Size);
        mkDir(args.path()/"rifData");
        mkDir(args.path()/"tableData");

        label curFileIndex = 0;

        if(writeOutputData)
        {
            forAll(zInterval, iz)
            {
                forAll(z2Interval, iz2)
                {

                    rifDataFiles.set
                    (
                        curFileIndex,
                        new OFstream
                        (
                            args.path()/"rifData"/
                            "rifData.Chi" + Foam::name(ChiInterval[ic]) + ".p" + Foam::name(p0) +
                            "bar.T" + Foam::name(tInterval[it]) + "K.Z" +
                            Foam::name(zInterval[iz])  + ".Z2" + Foam::name(z2Interval[iz2])
                            + ".dat"
                        )
                    );

                    rifTableFiles.set
                    (
                        curFileIndex,
                        new OFstream
                        (
                            args.path()/"tableData"/
                            "tableData.Chi" + Foam::name(ChiInterval[ic]) + ".p" + Foam::name(p0) +
                            "bar.T" + Foam::name(tInterval[it]) + "K.Z" +
                            Foam::name(zInterval[iz])  + ".Z2" + Foam::name(z2Interval[iz2])
                            + ".dat"
                        )
                    );

                    curFileIndex++;
                }
            }
        }
