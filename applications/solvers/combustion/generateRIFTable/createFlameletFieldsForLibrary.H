
    volScalarField TFlamelet0 = flamelets[0]->thermo().T();
    volScalarField& TFlamelet = flamelets[0]->thermo().T();
    
    PtrList<volScalarField>& YFlamelet(flamelets[0]().Y());
    dictionary fuelComposition(chemistryProperties.subDict("fuelComposition"));
    wordList fuelNames(fuelComposition.lookup("fuelNames"));

    fLibrary->setIndexes(YFlamelet, fuelNames);
    Info << "setIndexes for flameletCombustionLibrary" << endl;

    PtrList<volScalarField> YoutputFlamelet(fLibrary->outputSpecies().size());
    
    forAll(YoutputFlamelet, ns)
    {
        YoutputFlamelet.set
        (
            ns,
            new volScalarField
            (
                IOobject
                (
                    fLibrary->outputSpecies()[ns],
                    flamelets[0]->regionMesh().time().timeName(),
                    flamelets[0]->regionMesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                flamelets[0]->regionMesh(),
                dimensionedScalar("zero", dimless, 0.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );
    }

    volScalarField ZFlamelet = flamelets[0]->Y()[0];
    forAll(ZFlamelet, celli)
    {
        ZFlamelet[celli] = flamelets[0]->regionMesh().C()[celli].x();
    }

    label fuelInletIndex = -1;
    fuelInletIndex = flamelets[0]->regionMesh().boundaryMesh().findPatchID("fuel_inlet");
    label airInletIndex = -1;
    airInletIndex = flamelets[0]->regionMesh().boundaryMesh().findPatchID("air_inlet");
    
    volScalarField::Boundary& bZFlamelet = ZFlamelet.boundaryFieldRef();
    if((fuelInletIndex > -1) && (airInletIndex > -1))
    {
        forAll(ZFlamelet.boundaryField()[fuelInletIndex], facei)
        {
            bZFlamelet[fuelInletIndex][facei] = 1.0;
        }
        forAll(ZFlamelet.boundaryField()[airInletIndex], facei)
        {
            bZFlamelet[airInletIndex][facei] = 0.0;
        }
    }
    else
    {
        FatalErrorIn("Cannot find fuel or oxidant inlet patch names in region mesh") << nl << " check your mesh definition" << abort(FatalError);
    }
    
    volScalarField ChiFlamelet = 0.0 * ZFlamelet;

    //flamelets[0]().updateMixingFieldDistribution(curChi, GREAT);//update p from pAv//pressure is correct before creating the flamelet
    
    volScalarField pFlamelet = flamelets[0]->thermo().p();
    volScalarField TuFlamelet = TFlamelet0;
    
    volScalarField::Boundary& bTuFlamelet = TuFlamelet.boundaryFieldRef();
    if(fLibrary->assumeMixingLine())
    {
        forAll(TuFlamelet, celli)
        {
            TuFlamelet[celli] = T0;
            //Info << "Tu: " << TuFlamelet[celli] << endl;
        }
        forAll(TuFlamelet.boundaryField(), patchi)
        {
            forAll(TuFlamelet.boundaryField()[patchi], facei)
            {
                bTuFlamelet[patchi][facei] = T0;
            }
        }
    }//constant pressure, Tu doesn't change during one calculation
    
    volScalarField& hsFlamelet = flamelets[0]->thermo().he();
    volScalarField hFlamelet = hsFlamelet;
    forAll(flamelets[0]->Y(), ns)
    {
        volScalarField& Yi = flamelets[0]->Y()[ns];
        scalar Hf = flamelets[0]->gasProperties()[ns].Hf();
        forAll(hFlamelet, celli)
        {
            hFlamelet[celli] += Yi[celli] * Hf;
        }
       // hFlamelet.internalField() += Yi.internalField() * Hf;
    }
    
    volScalarField::Boundary& bhFlamelet = hFlamelet.boundaryFieldRef();
    forAll(hFlamelet.boundaryField(), patchi)
    {
        forAll(hFlamelet.boundaryField()[patchi], facei)
        {
            bhFlamelet[patchi][facei] = hsFlamelet.boundaryField()[patchi][facei];
        }
    }    
    
    forAll(flamelets[0]->Y(), ns)
    {
        forAll(flamelets[0]->Y()[ns].boundaryField(), patchi)
        {
            scalar Hf = flamelets[0]->gasProperties()[ns].Hf();
            forAll(hFlamelet.boundaryField()[patchi], facei)
            {
                bhFlamelet[patchi][facei] += flamelets[0]->Y()[ns].boundaryField()[patchi][facei] * Hf;
            }
        }
    }


    forAll(TFlamelet.boundaryField(), patchi)
    {
        const fvPatchScalarField& pT = TFlamelet.boundaryField()[patchi];
        fvPatchScalarField& ph = bhFlamelet[patchi];
       // fvPatchScalarField& pP = p_.boundaryField()[patchi];
        if (pT.fixesValue())
        {
            forAll(pT, facei)
            {

                gasHThermoPhysics mixture = 0.0 * flamelets[0]->gasProperties()[0];

                forAll(flamelets[0]->Y(), ns)
                {
                    mixture += flamelets[0]->Y()[ns].boundaryField()[patchi][facei] * flamelets[0]->gasProperties()[ns] ;
                }

                ph[facei] = mixture.Ha(p0, pT[facei]);

            }
        }
    }

    hFlamelet.correctBoundaryConditions();    
    

    volScalarField cFlamelet
    (
        IOobject
        (
            "cFlamelet",
            flamelets[0]->regionMesh().time().timeName(),
            flamelets[0]->regionMesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        flamelets[0]->regionMesh(),
        dimensionedScalar("cFlamelet", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName         
    );    
    
    volScalarField normalizedC = 0.0 * cFlamelet;
    volScalarField shSourceForLibrary = 0.0 * normalizedC;
    
    volScalarField c0Flamelet = fLibrary->c0
    (
        runTime.deltaTValue(),
        //flamelets[0]->regionMesh().time().deltaTValue(),
        ZFlamelet,
        0.0 * ZFlamelet,
        normalizedC,
        0.0 * normalizedC,
        ChiFlamelet,
        TuFlamelet,
        pFlamelet,
        shSourceForLibrary
    );
    
    //normalizedC.internalField() = 1.0;
    normalizedC.ref() = 1.0;

    forAll(normalizedC, celli)
    {
        if(ZFlamelet[celli] > fLibrary->zInterval()[zInterval.size()-2])
        /*if
        (
            ZFlamelet[celli] > min(fLibrary->ZMaxForLibrary(), fLibrary->zInterval()[zInterval.size()-2])
        )*/
        {
           // normalizedC[celli] = 0.0;
        }
    }
  /*  forAll(normalizedC.boundaryField(), patchi)
    {
        forAll(normalizedC.boundaryField()[patchi], facei)
        {
            normalizedC.boundaryField()[patchi][facei] = 1.0;
        }
    }*/
    normalizedC.correctBoundaryConditions();
    
    volScalarField cMaxFlamelet = fLibrary->cMax
    (   
        runTime.deltaTValue(),
        //flamelets[0]->regionMesh().time().deltaTValue(),
        ZFlamelet,
        0.0 * ZFlamelet,
        normalizedC,
        0.0 * normalizedC,
        ChiFlamelet,
        TuFlamelet,
        pFlamelet,
        shSourceForLibrary
    );

    normalizedC.ref() = 0.0;
    normalizedC.correctBoundaryConditions();
    
    volScalarField rhoFlamelet = flamelets[0]->thermo().rho();
