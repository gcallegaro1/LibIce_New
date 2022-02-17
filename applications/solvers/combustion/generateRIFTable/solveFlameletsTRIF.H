    //updateAlphaAndBeta(alphaPDF, betaPDF, Z, Z2);
    scalarField fuelMass(nFlamelets, 0.0);

    forAll(fuelMass, kk)
    {
        fuelMass[kk] = fvc::domainIntegrate(Fi[kk]*rho).value();
    }

    forAll(activeFlamelets, kk)
    {
        activeFlamelets[kk] = flamelets[kk]().isActive(Fi[kk]);
    }

    forAll(activeFlamelets, kk)
    {
        reduce(activeFlamelets[kk], orOp<bool>());
    }

    for(label nf = 0; nf < nFlamelets; nf++)
    {
        flamelets[nf]().updateMixingFieldDistribution(curChi, GREAT);
        //flamelets[nf]().evolveRegion();
        {    
            Info << "Evolve flamelet region with tabulated kinetics at Chist = 0" << endl;

            //volScalarField dpdt = 0.0;
            
        /*    PtrList<volScalarField>& YFlamelet = flamelets[0]->Y();
            dictionary fuelComposition(chemistry.subDict("fuelComposition"));
            wordList fuelNames(fuelComposition.lookup("fuelNames"));

            fLibrary->setIndexes(YFlamelet, fuelNames);
            Info << "setIndexes for flameletCombustionLibrary" << endl;

            PtrList<volScalarField> YoutputFlamelet(fLibrary->outputSpecies().size());
            forAll(YoutputFlamelet, ns)
            {
                YoutputFlamelet.set
                (
                    ns,
                    new volScalarField(flamelets[0]->Y()[0])
                );
                YoutputFlamelet[ns].internalField() = 0.0;
                YoutputFlamelet[ns].correctBoundaryConditions();
            }

            volScalarField ZFlamelet = flamelets[nf]->Y()[0];
            forAll(ZFlamelet, celli)
            {
                ZFlamelet[celli] = ZFlamelet.mesh().C()[celli].x();
            }

            label fuelInletIndex = -1;
            fuelInletIndex = ZFlamelet.mesh().boundaryMesh().findPatchID("fuel_inlet");
            label airInletIndex = -1;
            airInletIndex = ZFlamelet.mesh().boundaryMesh().findPatchID("air_inlet");
    
            if((fuelInletIndex > -1) && (airInletIndex > -1))
            {
                forAll(ZFlamelet.boundaryField()[fuelInletIndex], facei)
                {
                    ZFlamelet.boundaryField()[fuelInletIndex][facei] = 1.0;
                }
                forAll(ZFlamelet.boundaryField()[airInletIndex], facei)
                {
                    ZFlamelet.boundaryField()[airInletIndex][facei] = 0.0;
                }
            }
            else
            {
                FatalErrorIn("Cannot find fuel or oxidant inlet patch names in region mesh") << nl << " check your mesh definition" << abort(FatalError);
            }

            volScalarField ChiFlamelet = 0.0 * ZFlamelet;
            volScalarField pFlamelet = flamelets[0]->thermo().p();
            volScalarField TuFlamelet = TFlamelet0;
            
            volScalarField shSourceForLibrary = 0.0 * ZFlamelet;
            volScalarField pvSource = 0.0 * ZFlamelet;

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
                        TuFlamelet.boundaryField()[patchi][facei] = T0;
                    }
                }
            }*/
            
           // scalar time = runTime.value();
           // scalar deltaTValue = runTime.deltaTValue();
          //  dimensionedScalar deltaT = runTime.deltaT();


           // volScalarField TcorrEvap = thermo_.T();
           // volScalarField Cp = thermo().Cp();
          //  volScalarField pvSource = 0.0 * ZFlamelet;
          //  if(!StrangSplit_)
          //  {
            
            volScalarField pvSource =
            fLibrary->pvSource
            (
                runTime.deltaTValue(),
                ZFlamelet,
                0.0 * ZFlamelet,
                normalizedC,
                0.0 * normalizedC,
                ChiFlamelet,
                TuFlamelet,
                pFlamelet,
                rhoFlamelet,
                YFlamelet,
                hFlamelet,
                shSourceForLibrary
            )/rhoFlamelet;

 
            forAll(pvSource, celli)
            {
                //if(ZFlamelet[celli] > fLibrary->zInterval()[zInterval.size()-2])
                if
                (
                    ZFlamelet[celli] > min(fLibrary->ZMaxForLibrary(), fLibrary->zInterval()[zInterval.size()-2])
                )
                {
                    pvSource[celli] = 0.0;
                }
            }
            //volScalarField ChiLimited = Chi();

             /*   surfaceScalarField phic
                (
                    IOobject
                    (
                        "phic",
                        flamelets[nf]->regionMesh().time().timeName(),
                        flamelets[nf]->regionMesh(),
                        IOobject::NO_READ,
                        IOobject::NO_WRITE
                    ),
                    fvc::interpolate
                    (
                        fvc::grad
                        (
                            0.5 * flamelets[nf].Chi() * dimensionedScalar("one", dimLength*dimLength, 1.0)
                        )
                    )
                    &
                    flamelets[nf]->regionMesh().Sf()
                );*/

           /*     if(solveUpToMaxZ_)
                {
                    forAll(zForLibrary_, celli)
                    {
                        if(zForLibrary_[celli] > maxZ_)
                        {
                            pvSource[celli] = 0.0;
                        }
                    }
                }

                forAll(zForLibrary_, celli)
                {
                    if(zForLibrary_[celli] > zMaxForRR_)
                    {
                        Chi()[celli] = 0.0;
                        pvSource[celli] = 0.0;
                    }

                    if(solveUpToMaxZ_)
                    {
                        if
                        (
                            Chi()[celli] < SMALL
                        )
                        {
                            pvSource[celli] = 0.0;
                        }
                    }
                }*/
           /* forAll(pvSource, celli)
            {
                pvSource[celli] = pvSource[celli]*flamelets[0]->regionMesh().V()[celli];
            }*/
           // Info << "Maximum pvSource: " << max(pvSource).value() << endl;                

            solve 
            (
                fvm::ddt(cFlamelet) == pvSource
               // mesh.solver("Yi")
               // - fvm::laplacian(0.5 / Scc_ * Chi() * dimensionedScalar("one", dimLength*dimLength, 1.0), c_)
//               + (fvc::grad(c_) & fvc::grad(0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0)))
               // + fvm::div(phic , c_) - fvm::Sp(fvc::laplacian(0.5 * Chi() * dimensionedScalar("one", dimLength*dimLength, 1.0) ), c_)
//               ==
//                pvSource
            );
          //  Info << "Maximum cFlamelet: " << max(cFlamelet).value() << endl; 


           /*     if(fullyImplicit_)
                {
                    forAll(c_, celli)
                    {
                        if(c_[celli] < 1e-5*(cMax_[celli]-c0_[celli]))
                        {
                        cEqn.source()[celli] += pvSource[celli]*regionMesh().V()[celli];
                        }
                        else
                        {
                        cEqn.diag()[celli] -= regionMesh().V()[celli] * pvSource[celli] / c_[celli] ;
                        }
                    }

                    solverPerformance cSolve = cEqn.solve(primaryMesh().solver("YiRIF"));

                }
                else
                {

                    solverPerformance cSolve = solve(cEqn == pvSource ,primaryMesh().solver("YiRIF"));
                //cEqn.solve(primaryMesh().solver("YiRIF"));
                }*/



            if(fLibrary->useNormalizedC())
            {

                forAll(cFlamelet, celli)
                {
                    if(cFlamelet[celli] < 0)
                    {
                        normalizedC[celli] = 0.0;
                        cFlamelet[celli] = 0;
                    }
                    if(cFlamelet[celli] > cMaxFlamelet[celli])
                    {
                        normalizedC[celli] = 1.0;
                        cMaxFlamelet[celli] = 1.0;
                    }
                }

                normalizedC = cFlamelet;
            }
            else
            {
                normalizedC = (cFlamelet)/((cMaxFlamelet - c0Flamelet)+SMALL);

                forAll(cFlamelet, celli)
                {
                    cFlamelet[celli] = max(0.0, min(cFlamelet[celli], cMaxFlamelet[celli]-c0Flamelet[celli]));
                }
            }

            cFlamelet.correctBoundaryConditions();
            normalizedC.correctBoundaryConditions();


             /*   if(verbose_)
                {
                    Info << "Flamelet: " << index() <<  ", max normalized C = " << max(normalizedC).value() <<  ", min normalized C = " << min(normalizedC).value() << endl;
                }*/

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

               /* virtualFuelZ_ == Y_[fuelIndex_];
                virtualO2Z_ == Y_[o2Index_];
                virtualCO2Z_ == Y_[co2Index_];
                virtualCOZ_ == Y_[coIndex_];
                virtualH2OZ_ == Y_[h2oIndex_];
                virtualN2Z_ == Y_[n2Index_];
                virtualH2Z_ == Y_[h2Index_];*///computedVirtualSpeciesDistribution will do it in RIF


               // volScalarField& hs = thermo().he();

                //computeRhou();

                //updateHHu();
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
                

              //  hs.correctBoundaryConditions();
            rhoFlamelet  = flamelets[0]->thermo().rho();
            volScalarField::Boundary& brhoFlamelet = rhoFlamelet.boundaryFieldRef();
            forAll(rhoFlamelet.boundaryField(), patchi)
            {
                forAll(rhoFlamelet.boundaryField()[patchi], facei)
                {
                    gasHThermoPhysics rhoMixture = 0.0*flamelets[0]->gasProperties()[0];

                    forAll(YFlamelet, i)
                    {
                        rhoMixture += YFlamelet[i].boundaryField()[patchi][facei]*flamelets[0]->gasProperties()[i];
                    }

                    brhoFlamelet[patchi][facei] = rhoMixture.rho(pFlamelet.boundaryField()[patchi][facei], TFlamelet.boundaryField()[patchi][facei]);

                }
            }

            
            //}
           // else
          //  {
               // #include "solveTabulatedChemistryStrangSplitTRIF.H"
          //  }
            rhoFlamelet  = flamelets[0]->thermo().rho();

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
                        YFlamelet[i] = YoutputFlamelet[ns];
                    }
                }
            }
            flamelets[0]->updateParallelVectors();
            flamelets[0]->updateInterpolationVectors();
            bool& computedVirtualSpeciesDistribution = flamelets[0]->computedVirtualSpeciesDistribution();
            computedVirtualSpeciesDistribution = true;
            //bool& computedVirtualSpeciesDistribution = flamelets[0]->computedVirtualSpeciesDistribution();
            //computedVirtualSpeciesDistribution = false;
        }
    }
