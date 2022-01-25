
        label totZZ2Size = zInterval.size() * z2Interval.size();

        PtrList<OFstream> rifDataFiles(totZZ2Size);
        PtrList<OFstream> rifTableFiles(totZZ2Size);

        //rmDir(args.path()/"outputData");
        mkDir(args.path()/"outputData");

        label curFileIndex = 0;


        forAll(zInterval, iz)
        {
            forAll(z2Interval, iz2)
            {

                rifDataFiles.set
                (
                    curFileIndex,
                    new OFstream
                    (
                        args.path()/"outputData"/
                        "rifData.Chi" + Foam::name(ChiInterval[ic]) + ".p" + Foam::name(p0/1e5) +
                        "bar.T" + Foam::name(tInterval[it]) + "K.Z" +
                        Foam::name(zInterval[iz])  + ".Z2" + Foam::name(z2Interval[iz2])
                        + ".dat"
                    )
                );

                curFileIndex++;
            }
        }
