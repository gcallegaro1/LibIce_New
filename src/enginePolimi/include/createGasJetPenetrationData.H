
Switch computeGasJetPenetration(thermo.lookupOrDefault("computeGasJetPenetration", false));

vectorField jetNozzleLocations(0);
vectorField jetDirs(0);
wordList gasJetFieldNames(0);
scalarField jetThreshold(0);

List<OFstream*> gasJetPen(0);


if(computeGasJetPenetration)
{

    dictionary gasJetDict(thermo.subDict("gasJetPenetration"));

    jetNozzleLocations = vectorField(gasJetDict.lookup("jetNozzleLocations"));
    jetDirs = vectorField(gasJetDict.lookup("jetDirs"));    
    gasJetFieldNames = wordList(gasJetDict.lookup("gasJetFieldNames"));
    jetThreshold = scalarField(gasJetDict.lookup("jetThreshold"));
    
    if(jetNozzleLocations.size() != gasJetFieldNames.size())
    {
        FatalErrorIn("size of jetNozzleLocations and gasJetFieldNames must be the same") << abort(FatalError);
    }
    
    if(jetNozzleLocations.size() != jetThreshold.size())
    {
        FatalErrorIn("size of jetNozzleLocations and jetThreshold must be the same") << abort(FatalError);
    }

    gasJetPen.setSize(jetThreshold.size());

    forAll(gasJetPen, fi)
    {
        gasJetPen[fi] = new OFstream(path/"jetPenetration"+gasJetFieldNames[fi]+"n"+Foam::name(fi)+"thr"+Foam::name(jetThreshold[fi]));
    }

}


