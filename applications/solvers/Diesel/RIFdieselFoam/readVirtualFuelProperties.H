    Switch virtualFuel(chemistryProperties.lookupOrDefault("virtualFuel", false));
    wordList outputSpecies(0);

    #ifndef _dualFuelRIF
    
    if(virtualFuel)
    {

        Info << "RIF model will be operated with virtual fuel approach" << endl;

        outputSpecies = wordList(chemistryProperties.lookup("outputSpeciesForVirtualFuel"));
    }

    #endif
    labelList outputSpeciesIndex(outputSpecies.size(), -1);

    wordList flameletNames = flamelets[0]().flameletSpecies();

    #ifndef _dualFuelRIF

    forAll(flameletNames, kk)
    {
        forAll(outputSpecies, jj)
        {
            if(flameletNames[kk] == outputSpecies[jj])
            {
                outputSpeciesIndex[jj] = kk;
            }
        }
    }

    if(fLibrary->outputSpecies().size() == 0)
    {
        forAll(outputSpeciesIndex, kk)
        {
            if(outputSpeciesIndex[kk] < 0)
            {
                FatalErrorIn("Species called ") << outputSpecies << " not found in chemical mechanism" << abort(FatalError);
            }
        }
    }
    
    #endif

    PtrList<volScalarField> Youtput(0);

    #ifndef _dualFuelRIF

    if(fLibrary->outputSpecies().size() == 0)
    {
        Youtput.setSize(outputSpecies.size());
    }
    else
    {
        Youtput.setSize(fLibrary->outputSpecies().size());
        outputSpecies.setSize(fLibrary->outputSpecies().size());
        forAll(outputSpecies, ns)
        {
            outputSpecies[ns] = fLibrary->outputSpecies()[ns];
        }

        Info << "output species are: " << outputSpecies << endl;

    }


    forAll(Youtput, kk)
    {
        Youtput.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "output-" + outputSpecies[kk],
                    runTime.timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar("zero", dimless, 0.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );
    }

    wordList CFDSpecies(Y.size());
    forAll(CFDSpecies, kk)
    {
        CFDSpecies[kk] = Y[kk].name();
    }

    forAll(flamelets, nf)
    {
        flamelets[nf]().setVirtualFuelIndexes(CFDSpecies, outputSpecies, fuelName);
    }


    PtrList<volScalarField> YtempOutput(Youtput.size());
    forAll(YtempOutput, ns)
    {
        YtempOutput.set
        (
            ns,
            new volScalarField(Youtput[ns].name()+"temp",Youtput[ns])
        );
        YtempOutput[ns] = 0.0;
        YtempOutput[ns].correctBoundaryConditions();
    }

    #endif

