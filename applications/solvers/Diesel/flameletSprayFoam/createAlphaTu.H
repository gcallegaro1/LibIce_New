

    const volScalarField&  alphat = RASthermophysicalTransporteddyDiffusivity->alphat();

    wordList alphatuBoundaryTypes(alphat.boundaryField().size());

    const volScalarField::Boundary& alphabf = alphat.boundaryField();

    alphatuBoundaryTypes = alphabf.types();

    forAll(alphabf, patchi)
    {
        if (isA<Foam::compressible::AngelbergerWallFunctionFvPatchScalarField>(alphabf[patchi]))
        {
            alphatuBoundaryTypes[patchi] = Foam::compressible::unburnedAngelbergerWallFunctionFvPatchScalarField::typeName;
        }
        if (isA<Foam::compressible::HuhChangWallFunctionFvPatchScalarField>(alphabf[patchi]))
        {
            alphatuBoundaryTypes[patchi] = Foam::compressible::unburnedHuhChangWallFunctionFvPatchScalarField::typeName;
        }
        if (isA<Foam::compressible::HanReitzWallFunctionFvPatchScalarField>(alphabf[patchi]))
        {
            alphatuBoundaryTypes[patchi] = Foam::compressible::unburnedHanReitzWallFunctionFvPatchScalarField::typeName;
        }
    }

    volScalarField alphaTu
    (
        IOobject
        (
            "alphatu",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", RASthermophysicalTransporteddyDiffusivity->alphaEff()().dimensions(), 0.0),
        alphatuBoundaryTypes
    );

    scalar Prtu = 1.0;

    if(turbulence->found("RASModel"))
    {    
        word RASModelName = turbulence->lookup("RASModel");

        if(turbulence->found(RASModelName+"Coeffs"))
        {
            dictionary turbulenceModelSubDict(turbulence->subDict(RASModelName+"Coeffs"));

            if(turbulenceModelSubDict.found("Prt"))
            {
                Prtu = readScalar(turbulenceModelSubDict.lookup("Prt"));
            }
        }
    }
    else
    {
        dictionary RASSubDict(turbulence->subDict("RAS"));
        
        word turbulenceModelName = RASSubDict.lookup("model");
    
        if(RASSubDict.found(turbulenceModelName+"Coeffs"))
        {
            dictionary turbulenceModelSubDict(RASSubDict.subDict(turbulenceModelName+"Coeffs"));

            if(turbulenceModelSubDict.found("Prt"))
            {
                Prtu = readScalar(turbulenceModelSubDict.lookup("Prt"));
            }
        }
    }

    alphaTu = thermo.alpha() + turbulence->muEff()/Prtu;
    alphaTu.correctBoundaryConditions();






