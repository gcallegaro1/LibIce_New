    //OFstream meshBlocks(path+"/../"+"blocks.bmsh");
    OFstream meshBlocks("./blocks.bmsh");

    forAll(prechamberBlockStrings, blocki)
    {
//        meshBlocks << (prechamberBlockStrings[blocki]) << endl;

        forAll(prechamberBlockStrings[blocki], chari)
        {
            meshBlocks << (prechamberBlockStrings[blocki][chari]);
        }
        meshBlocks << endl;
    }
