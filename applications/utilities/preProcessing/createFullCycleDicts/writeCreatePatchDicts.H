//Write createPatchDicts

fileName    createPatchFileNameTEMPLATE(args.rootPath()+"/"+args.caseName()+"/system/include/createPatchDict/include/createPatchDict_temp");

{//<-----FARE LOOP SU FASI!
    // *** EXHAUST PHASE

    currentPhase = EXHAUST;//<-----FARE LOOP SU FASI!

    // Create dictionary from template
    word        createPatchDictName("createPatchDict_"+word(enginePhaseName[currentPhase]));
    fileName    createPatchFileName(args.rootPath()+"/"+args.caseName()+"/system/include/createPatchDict/"+createPatchDictName);

    cmd = "cp "+createPatchFileNameTEMPLATE+" "+createPatchFileName;
    systemc(cmd,debug,writeOnlyCommands);

    // Load dictionary
    IFstream    createPatchFile(createPatchFileName);
    dictionary  createPatchDict(createPatchFile);

    IOdictionary IOcreatePatchDict
    (
        IOobject
        (
            createPatchDictName,
            engineCycles.time().system()+"/include/createPatchDict",
            engineCycles.db(),
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        )
    );

    DynamicList<dictionary> finalPatches(IOcreatePatchDict.lookup("patches"));
    dictionary examplePatchDict = finalPatches[0];

/*
    forAll(patch, addedI)
    {
        const dictionary& dict = patchSources[addedI];
        addedPatchNames.insert(dict.lookup("name"));
    }
*/

}


currentPhase = OVERLAP;

currentPhase = NO_OVERLAP;

currentPhase = INTAKE;

currentPhase = COMPRESSION;


/*
//Create directory
cmd = "mkdir case"+angle+"/constant/triSurface";

systemc(cmd,debug,writeOnlyCommands);
*/
