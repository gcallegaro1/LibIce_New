    //OFstream arcFile(path+"/../"+"arcs.bmsh");
    OFstream arcFile("./arcs.bmsh");

    forAll(arcPoints, arci)
    {

        string arcString = "arc " + Foam::name(arcPoints[arci][0]) + " " + Foam::name(arcPoints[arci][1]);
        arcString += " (" + Foam::name(arcR[arci][0]) + " " + Foam::name(arcR[arci][1]) +  " " + Foam::name(arcR[arci][2]) + ")" ;

        forAll(arcString, chari)
        {
            arcFile << arcString[chari];
        }
        arcFile << endl;
    }

