Switch writeSpeciesData
(
    runTime.controlDict().lookupOrDefault
    (
        "writeSpeciesData", false
    )
);

PtrList<OFstream> speciesMass(0);
PtrList<OFstream> speciesMoles(0);

wordList speciesForOutput(0);

labelList outputFilesSpeciesIndex(0);

if(writeSpeciesData)
{

    mkDir(path/"species");

    dictionary speciesDict
    (
        runTime.controlDict().subDict
        (
            "species"
        )
    );
    
    speciesForOutput = wordList(speciesDict.lookup("outputSpecies"));
    
    outputFilesSpeciesIndex.setSize(speciesForOutput.size());
    
    forAll(speciesForOutput, i)
    {
        if(composition.contains(speciesForOutput[i]))
        {
            Info << "Found chemical species " << speciesForOutput[i] << endl;
        }
        else
        {
            FatalErrorIn("Chemical species called ") << speciesForOutput[i] << " not found" << abort(FatalError) << endl;
        }                   
    }
    
    forAll(speciesForOutput, so)
    {
        forAll(Y, ns)
        {
            if(Y[ns].name() == speciesForOutput[so])
            {
                outputFilesSpeciesIndex[so] = ns;    
            }
        }        
    }

    
    Switch writeMass(speciesDict.lookupOrDefault("writeMass", false));
    Switch writeMoles(speciesDict.lookupOrDefault("writeMoles", false));
    
    if(writeMass)
    {

        speciesMass.setSize(speciesForOutput.size());
    
        forAll(speciesForOutput, i)
        {
            speciesMass.set
            (
                i,
                new OFstream(path+"/species/"+speciesForOutput[i]+".mass")        
            );
        }
    }
    
    if(writeMoles)
    {

        speciesMoles.setSize(speciesForOutput.size());

        forAll(speciesForOutput, i)
        {
            speciesMoles.set
            (
                i,
                new OFstream(path+"/species/"+speciesForOutput[i]+".moles")        
            );
        }
    }
    
}

