Switch computeJetJetInteraction(false);

if(runTime.controlDict().found("computeJetJetInteraction"))
{
    computeJetJetInteraction = Switch(runTime.controlDict().lookup("computeJetJetInteraction"));
}

List<OFstream*> JJInterOut(0);

scalar mainJJFuelThreshold = 1e-3;

wordList pilotFuelFields(0);
wordList mainFuelFields(0);        

if(computeJetJetInteraction)
{
    dictionary jetJetInteractionDict(runTime.controlDict().subDict("jetJetInteraction"));
    pilotFuelFields = wordList(jetJetInteractionDict.lookup("pilotFuelFields"));
    mainFuelFields = wordList(jetJetInteractionDict.lookup("mainFuelFields"));        
    
    if(pilotFuelFields.size() != mainFuelFields.size())
    {
        FatalErrorIn("") << nl 
                << "Entries pilotFuelFields and mainFuelFields must have the same size" << abort(FatalError);
    }

    JJInterOut.setSize(mainFuelFields.size());

    forAll(mainFuelFields, mfi)
    {   
        word fileName = pilotFuelFields[mfi]+"Inter"+mainFuelFields[mfi];
        JJInterOut[mfi] = new OFstream(path+"/"+fileName+extension);   
    }

}



