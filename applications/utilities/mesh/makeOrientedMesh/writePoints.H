    //OFstream meshPoints(path+"/../"+"points.bmsh");
    OFstream meshPoints("./points.bmsh");

    forAll(ptsPrechamber, pointi)
    {
        meshPoints << ptsPrechamber[pointi] << endl;
    }
