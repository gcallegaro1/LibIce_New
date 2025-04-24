if(args.optionFound("writeFields"))
{
    forAll(fieldsToWrite,fieldI)
    {
        Info << "Check if field " << fieldsToWrite[fieldI] << " exists." << endl;
        //- Try to read fieldI

        IOobject headerFieldI
        (
            fieldsToWrite[fieldI],
            runTime.timeName(),
            mesh,
            IOobject::NO_READ
        );

        // check if field exists and can be read
        if (headerFieldI.typeHeaderOk<volScalarField>(true))
        {
            Info << "--> Field " << fieldsToWrite[fieldI] << " already exist! DO NOT WRITE!" << endl;
        }
        else
        {
            if (fieldsToWrite[fieldI] == "rho")
            {
                Info << "--> Field " << fieldsToWrite[fieldI] << " can be written and it does not exist -> write at time " << runTime.timeName() << endl;
                
                rho.write();
            }
            else
            {
                Info << "--> Field " << fieldsToWrite[fieldI] << " it does not exist but it CANNOT be written!" << endl;
            }
        }
    }

}
