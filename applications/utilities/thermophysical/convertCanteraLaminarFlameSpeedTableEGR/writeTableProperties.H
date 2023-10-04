    {

        fileName tablePath(args.path());

        IOdictionary tableProperties
        (
            IOobject
            (
                "tableProperties",
                runTime.constant(),
                mesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE,
                false

            )
        );

        tableProperties.add("eqvrValues", eqvInterval);
        tableProperties.add("tValues", tInterval);
        tableProperties.add("pValues", pInterval);
        tableProperties.add("EGRValues", egrInterval);

        OFstream dataStream(tablePath/"tableProperties");
        Info << "dataStream = " << dataStream << endl;
        tableProperties.writeData(dataStream);


    }

    laminarFlameSpeedTable.write();
    deltaLTable.write();
