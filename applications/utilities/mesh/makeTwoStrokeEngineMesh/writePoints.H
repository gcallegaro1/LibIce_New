    OFstream meshPoints(path+"/../"+"points.bmsh");

    forAll(points, pointi)
    {
        meshPoints << points[pointi] << endl;
    }
