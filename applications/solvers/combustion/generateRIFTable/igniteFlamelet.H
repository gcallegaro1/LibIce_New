  //  volScalarField& hsFlamelet = flamelets[0]->thermo().he();
 //   volScalarField hFlamelet = hsFlamelet;
  //  volScalarField& TFlameletIgn = flamelets[0]->thermo().T();

    Info << "Igniting flamelet at Tu = " << T0 << ", p = " << p0 << endl;
    Info << "Before ignition, max T = " << max(TFlamelet)<< ", min T = " << min(TFlamelet) << endl;

/*    forAll(flamelets[0]->Y(), ns)
    {
        volScalarField& Yi = flamelets[0]->Y()[ns];
        scalar Hc = flamelets[0]->gasProperties()[ns].Hc();
        hFlamelet.internalField() += Yi.internalField() * Hc;
    }
    
    forAll(hFlamelet.boundaryField(), patchi)
    {
        forAll(hFlamelet.boundaryField()[patchi], facei)
        {
            hFlamelet.boundaryField()[patchi][facei] = hsFlamelet.boundaryField()[patchi][facei];
        }
    }    
    
    forAll(flamelets[0]->Y(), ns)
    {
        forAll(flamelets[0]->Y()[ns].boundaryField(), patchi)
        {
            scalar Hc = flamelets[0]->gasProperties()[ns].Hc();
            forAll(hFlamelet.boundaryField()[patchi], facei)
            {
                hFlamelet.boundaryField()[patchi][facei] += flamelets[0]->Y()[ns].boundaryField()[patchi][facei] * Hc;
            }
        }
    }


    forAll(TFlamelet.boundaryField(), patchi)
    {
        const fvPatchScalarField& pT = TFlamelet.boundaryField()[patchi];
        fvPatchScalarField& ph = hFlamelet.boundaryField()[patchi];
       // fvPatchScalarField& pP = p_.boundaryField()[patchi];
        if (pT.fixesValue())
        {
            forAll(pT, facei)
            {

                gasHThermoPhysics mixture = 0.0 * flamelets[0]->gasProperties()[0];

                forAll(flamelets[0]->Y(), ns)
                {
                    mixture += flamelets[0]->Y()[ns].boundaryField()[patchi][facei] / flamelets[0]->gasProperties()[ns].W() * flamelets[0]->gasProperties()[ns] ;
                }

                ph[facei] = mixture.Ha(p0, pT[facei]);

            }
        }
    }

    hFlamelet.correctBoundaryConditions();*/


   // normalizedC.internalField() = 1.0;
    forAll(normalizedC, celli)
    {
        normalizedC[celli] = 1.0;
    }
    /*forAll(normalizedC.boundaryField(), patchi)
    {
        forAll(normalizedC.boundaryField()[patchi], facei)
        {
            normalizedC.boundaryField()[patchi][facei] = 1.0;
        }
    }*/
    normalizedC.correctBoundaryConditions();
    

    fLibrary->updateComposition
    (
        YFlamelet,
        YoutputFlamelet,
        ZFlamelet,
        0.0*normalizedC,
        normalizedC,
        0.0*normalizedC,
        ChiFlamelet,
        TuFlamelet,
        pFlamelet
    );
    
    /*forAll(flamelets[0]->Y(), ns)
    {
        if(flamelets[0]->Y()[ns].name() == "CO2")
        {
            forAll(flamelets[0]->Y()[ns], celli)
            {
                Info << ZFlamelet[celli] << "," << flamelets[0]->Y()[ns][celli]  << endl;
            }
            
        }
        
    }*/
     

    forAll(TFlamelet, celli)
    {
        gasHThermoPhysics mixture = 0.0 * flamelets[0]->gasProperties()[0];
        forAll(YFlamelet, ns)
        {
            mixture += YFlamelet[ns][celli] * flamelets[0]->gasProperties()[ns];
        }

        TFlamelet[celli] = mixture.THa(hFlamelet[celli], pFlamelet[celli], 1000.0);
        hsFlamelet[celli] = mixture.Hs(pFlamelet[celli], TFlamelet[celli]);
     //   TfromHsFirst[celli] = mixture.THs(hsFlamelet[celli], pFlamelet[celli], TfromH[celli]);
    }

    forAll(hFlamelet.boundaryField(), patchi)
    {
        fvPatchScalarField& ph = bhFlamelet[patchi];
        const fvPatchScalarField& pT = TFlamelet.boundaryField()[patchi];
        const fvPatchScalarField& pP = pFlamelet.boundaryField()[patchi];
        if (pT.fixesValue())
        {
            forAll(pT, facei)
            {

                gasHThermoPhysics mixture = 0.0 * flamelets[0]->gasProperties()[0];
                forAll(YFlamelet, ns)
                {
                    mixture += YFlamelet[ns].boundaryField()[patchi][facei] * flamelets[0]->gasProperties()[ns];
                }

                ph[facei] = mixture.Ha(pP[facei], pT[facei]);

            }
        }
    }

    hFlamelet.correctBoundaryConditions();

    volScalarField::Boundary& bhsFlamelet = hFlamelet.boundaryFieldRef();
    forAll(hsFlamelet.boundaryField(), patchi)
    {
        forAll(hsFlamelet.boundaryField()[patchi], facei)
        {
            bhsFlamelet[patchi][facei] = hFlamelet.boundaryField()[patchi][facei];
        }
    }

    forAll(hsFlamelet.boundaryField(), patchi)
    {
        forAll(hsFlamelet.boundaryField()[patchi], facei)
        {
            forAll(YFlamelet, ns)
            {
                bhsFlamelet[patchi][facei] -= YFlamelet[ns].boundaryField()[patchi][facei] * flamelets[0]->gasProperties()[ns].Hf();
            }
        }
    }

    hsFlamelet.correctBoundaryConditions();

    flamelets[0]->thermo().correct();
    
    flamelets[0]->virtualFuelZ() = flamelets[0]->thermo().composition().Y(fuelName);
    flamelets[0]->virtualO2Z() = flamelets[0]->thermo().composition().Y("O2");
    flamelets[0]->virtualCO2Z() = flamelets[0]->thermo().composition().Y("CO2");
    flamelets[0]->virtualCOZ() = flamelets[0]->thermo().composition().Y("CO");
    flamelets[0]->virtualH2OZ() = flamelets[0]->thermo().composition().Y("H2O");
    flamelets[0]->virtualN2Z() = flamelets[0]->thermo().composition().Y("N2");
    flamelets[0]->virtualH2Z() = flamelets[0]->thermo().composition().Y("H2");
    
    forAll(YoutputFlamelet, ns)
    {
        forAll(YFlamelet, i)
        {
            if(YFlamelet[i].name() == YoutputFlamelet[ns].name())
            {
                Info << "output species name: " << YFlamelet[i].name() << endl;
                YFlamelet[i] = YoutputFlamelet[ns];
            }
        }
    }
    flamelets[0]->updateParallelVectors();
    flamelets[0]->updateInterpolationVectors();
    bool& computedVirtualSpeciesDistribution = flamelets[0]->computedVirtualSpeciesDistribution();
    computedVirtualSpeciesDistribution = true;
    
    //virtual species and its interpolator will not be updated


    Info << "After ignition, max T = " << max(TFlamelet) << ", min T = " << min(TFlamelet) << endl;
