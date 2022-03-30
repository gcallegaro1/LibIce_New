    Info << "Writing table" << endl;
    forAll(segregatedTableData, i)
    {
//        OFstream dataStream(tablePath/segregatedTableData[i].name());
//        segregatedTableData[i].writeData(dataStream);
        segregatedTableData[i].write();
    }

    OFstream dataStream(tablePath/"segregatedCOmegaDot");
//    segregatedCOmegaDot.writeData(dataStream);
    segregatedCOmegaDot.write();
