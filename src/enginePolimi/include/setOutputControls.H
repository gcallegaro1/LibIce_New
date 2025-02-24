Switch writeFullOutputData(runTime.controlDict().lookupOrDefault("writeFullOutputData", false));

if(!writeFullOutputData)
{
 
    /* 
        // * * * Example of "noWriteFields" list in "controlDict" dictionary:
        
        noWriteFields
        (
            normalizedCForRR        //<---- the volScalarField "normalizedCForRR" will NOT be printed
            cForRR                  //<---- the volScalarField "normalizedCForRR" will NOT be printed
        );    
    */   
    
    if(runTime.controlDict().found("noWriteFields"))
    {
        Info << "Reading controlDict -> noWriteFields dictionary:" << endl;    
        
        wordList noWriteFields
        (
            runTime.controlDict().lookup
            (
                "noWriteFields"
            )
        );
        
        label sizeNoWriteFields = noWriteFields.size();

        for(label j = 0; j < sizeNoWriteFields; j++)
        {	        
 	        word fieldNameI = noWriteFields[j];	       
 	        
 	        if(mesh.foundObject<volScalarField>(fieldNameI))
            {
                volScalarField& fieldI =
                const_cast<volScalarField&>
                (
                    mesh.lookupObject<volScalarField>(fieldNameI)
                );
                
                fieldI.writeOpt() = IOobject::NO_WRITE;
                
                Info << "   volScalarField " << fieldNameI << " FOUND and it will not be written" << endl;
            }
            else if (runTime.foundObject<volScalarField>(fieldNameI))
            {
                volScalarField& fieldI =
                const_cast<volScalarField&>
                (
                    runTime.lookupObject<volScalarField>(fieldNameI)
                );
                
                fieldI.writeOpt() = IOobject::NO_WRITE;
                
                Info << "   volScalarField " << fieldNameI << " FOUND and it will not be written" << endl;
            }
            else
            {
                Info << "   volScalarField " << fieldNameI << " NOT FOUND!" << endl;
            }
 	    }
    }
    

/*
    cForRR.writeOpt() = IOobject::NO_WRITE;
    normalizedCForRR.writeOpt() = IOobject::NO_WRITE;
    forAll(Ztracers, i)
    {
        Ztracers[i].writeOpt() = IOobject::NO_WRITE;
    }
*/
}

if(runTime.controlDict().found("writeFields"))
{
    Info << "Reading controlDict -> writeFields dictionary:" << endl;    
    
    wordList writeFields
    (
        runTime.controlDict().lookup
        (
            "writeFields"
        )
    );
    
    for(word fieldNameI : writeFields)
    {
        if(mesh.foundObject<volScalarField>(fieldNameI))
        {
            volScalarField& fieldI =
            const_cast<volScalarField&>
            (
                mesh.lookupObject<volScalarField>(fieldNameI)
            );
            
            fieldI.writeOpt() = IOobject::AUTO_WRITE;
            
            Info << "   volScalarField " << fieldNameI << " FOUND and it will be written" << endl;
        }
        else if (runTime.foundObject<volScalarField>(fieldNameI))
        {
            volScalarField& fieldI =
            const_cast<volScalarField&>
            (
                runTime.lookupObject<volScalarField>(fieldNameI)
            );
            
            fieldI.writeOpt() = IOobject::AUTO_WRITE;
            
            Info << "   volScalarField " << fieldNameI << " FOUND and it will be written" << endl;
        }
        else
        {
            Info << "   volScalarField " << fieldNameI << " NOT FOUND!" << endl;
        }
    }
}
