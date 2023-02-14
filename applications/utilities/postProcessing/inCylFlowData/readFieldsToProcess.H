//- Read default name for fieldI, if present in fieldI sub-dictionary (for fields not available that needed to be computed)

word defaultFieldIName("Ydefault");
Switch readDefFieldI = false;
readDefFieldI = fieldIDict.readIfPresent("defaultField", defaultFieldIName);
if(readDefFieldI)
{
    Info << "--> Read from " << fieldIDictName << " : defaultFieldName = " << defaultFieldIName << endl;
}


//- Read fieldI

IOobject headerFieldI
(
    fieldsToProcess[fieldI],
    runTime.timeName(),
    mesh,
    IOobject::NO_READ
);

// check if field exists and can be read
if (headerFieldI.typeHeaderOk<volScalarField>(true))
{

    fieldsToProcessOutput.append
    (
        autoPtr<volScalarField>
        (
            new volScalarField
            (
                IOobject
                (
                    fieldsToProcess[fieldI],
                    runTime.timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                ),
                mesh
            )
        )   
    );

}
else
{
    Info << "--> Header not ok for field " << fieldsToProcess[fieldI] << " : read as default the field " << defaultFieldIName << endl;
    
    volScalarField defaultFieldI
    (
        IOobject
        (
            defaultFieldIName,
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        ),
        mesh
    );

    fieldsToProcessOutput.append
    (
        autoPtr<volScalarField>
        (
            new volScalarField
            (
                IOobject
                (
                    fieldsToProcess[fieldI],
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                defaultFieldI
            )
        )
    );

}


//fields.add(fieldsToProcessOutput[fieldI]);
