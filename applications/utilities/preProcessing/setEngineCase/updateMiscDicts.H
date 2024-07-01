if (engineSetup.found("constant"))
{
    dictionary constantDict = engineSetup.subDict("constant");
    
    Info << "Updating the following dictionaries in " + caseName + "/constant:" << endl;

    const List<keyType>& keysConstant = constantDict.keys();
    forAll(keysConstant, keyII)
    {
        const keyType& key = keysConstant[keyII];
        if (constantDict.isDict(key))
        {
            Info << "\t" << key << endl;
        }
    }

    forAll(keysConstant, keyII)
    {
        const keyType& key = keysConstant[keyII];
        if (constantDict.isDict(key))
        {
            IOdictionary dictToUpdate
                (
                    IOobject
                    (
                        key,
                        caseRunTime.constant(),
                        caseRunTime,
                        IOobject::READ_IF_PRESENT,
                        IOobject::NO_WRITE
                    )
                );

                Info << constantDict.subDict(key) << endl;
                dictToUpdate.merge(constantDict.subDict(key));
                dictToUpdate.regIOobject::writeObject\
                (
                    IOstream::streamFormat::ASCII,  //Do not write dictionary in binary
                    IOstream::currentVersion,
                    caseRunTime.writeCompression(),
                    true
                );
        }
    }
}

if (engineSetup.found("system"))
{
    dictionary systemDict = engineSetup.subDict("system");
    
    Info << "Updating the following dictionaries in " + caseName + "/system:" << endl;

    const List<keyType>& keysSystem = systemDict.keys();
    forAll(keysSystem, keyII)
    {
        const keyType& key = keysSystem[keyII];
        if (systemDict.isDict(key))
        {
            Info << "\t" << key << endl;
        }
    }

    forAll(keysSystem, keyII)
    {
        const keyType& key = keysSystem[keyII];
        if (systemDict.isDict(key))
        {
            IOdictionary dictToUpdate
                (
                    IOobject
                    (
                        key,
                        caseRunTime.system(),
                        caseRunTime,
                        IOobject::READ_IF_PRESENT,
                        IOobject::NO_WRITE
                    )
                );

                Info << systemDict.subDict(key) << endl;
                dictToUpdate.merge(systemDict.subDict(key));
                dictToUpdate.regIOobject::writeObject\
                (
                    IOstream::streamFormat::ASCII,  //Do not write dictionary in binary
                    IOstream::currentVersion,
                    caseRunTime.writeCompression(),
                    true
                );
        }
    }
}
