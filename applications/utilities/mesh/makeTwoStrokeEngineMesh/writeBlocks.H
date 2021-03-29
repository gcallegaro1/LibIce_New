    OFstream meshBlocks(path+"/../"+"blocks.bmsh");

    forAll(prechamberBlockStrings, blocki)
    {
        forAll(prechamberBlockStrings[blocki], chari)
        {
            meshBlocks << (prechamberBlockStrings[blocki][chari]);
        }
        meshBlocks << endl;
    }
