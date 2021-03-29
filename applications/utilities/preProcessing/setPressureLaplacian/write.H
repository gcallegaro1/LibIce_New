    if (runTime.outputTime())
    {
        volScalarField::Internal& Tint = T;
        volScalarField::Internal& pint = p;

        Tint = TLaplacian.internalField();
        pint = pLaplacian.internalField();

        T.write();
        p.write();

        runTime.write();
    }
