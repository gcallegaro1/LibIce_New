    scalar minrhou = min(rhou.internalField()).value();
    scalar maxrhou = max(rhou.internalField()).value();
    scalar minhu = min(hu.internalField()).value();
    scalar maxhu = max(hu.internalField()).value();
    reduce(maxhu, maxOp<scalar>());
    reduce(maxrhou, maxOp<scalar>());
    reduce(minhu, minOp<scalar>());
    reduce(minrhou, minOp<scalar>());

    //Info << "0: hu max = " << maxhu << ", hu min = " << minhu << ", rhou max = " << maxrhou << ", rhou min = " << minrhou << endl;
    
    //Info << "update rhou, max p = " << max(p).value() << ", min p = " << min(p).value() << ", max Tu = " << max(Tu).value() << ", min Tu = " << min(Tu).value() << endl;
    
    if(verbose)
    {
        forAll(Ytracers, kk)
        {
            Info << Ytracers[kk].name() << ", max = " << max(Ytracers[kk]).value() << ", min = " << min(Ytracers[kk]).value()  << endl;
        }
    }
    
    forAll(rhou, celli)
    {
        gasMixtureProperties mixture = 0.0 * gasProperties[0];

        scalarField Yunb(Y.size());
        forAll(Yunb, kk)
        {
            Yunb[kk] = Ytracers[kk][celli];
        }

        forAll(Yunb, ns)
        {
            mixture += Yunb[ns] * gasProperties[ns];
        }

        rhou[celli] = mixture.rho(p[celli], Tu[celli]);
        alphau[celli] = mixture.alphah(p[celli], Tu[celli]);
        muu[celli] = mixture.mu(p[celli], Tu[celli]);
        Cpu[celli] = mixture.Cp(p[celli], Tu[celli]);
        kappau[celli] = mixture.kappa(p[celli], Tu[celli]);
    }

    volScalarField::Boundary& rhoub = rhou.boundaryFieldRef();
    volScalarField::Boundary& alphaub = alphau.boundaryFieldRef();
    volScalarField::Boundary& muub = muu.boundaryFieldRef();
    volScalarField::Boundary& Cpub = Cpu.boundaryFieldRef();
    volScalarField::Boundary& kappaub = kappau.boundaryFieldRef();
    
    forAll(rhou.boundaryField(), patchi)
    {

        forAll(rhou.boundaryField()[patchi], facei)
        {

            gasMixtureProperties mixture = 0.0 * gasProperties[0];

            scalarField Yunb(Y.size());
            forAll(Yunb, kk)
            {
                Yunb[kk] = Ytracers[kk].boundaryField()[patchi][facei];
            }

            forAll(Yunb, ns)
            {
                mixture += Yunb[ns] * gasProperties[ns];
            }

            rhoub[patchi][facei] = mixture.rho(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
            alphaub[patchi][facei] = mixture.alphah(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
            muub[patchi][facei] = mixture.mu(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
            Cpub[patchi][facei] = mixture.Cp(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
            kappaub[patchi][facei] = mixture.kappa(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
        }

    }

    rhou.correctBoundaryConditions();
    
    if(verbose)
    {
        Info << "rhou max = " << max(rhou).value() << ", rhou min = " << min(rhou).value() << endl;
        Info << "rho max = " << max(rho).value() << ", rho min = " << min(rho).value() << endl;
        Info << "Pre hu Eqn: max Tu = " << max(Tu).value() << ", min Tu = " << min(Tu).value() << endl;

        Info << "dpdt source min = " << max(rho/rhou*DpDt).value() << ", dpdt source max = " << min(rho/rhou*DpDt).value() << endl;
    }
            
//    Pout << "Pre hu Eqn = " << max(Tu.internalField()) << ", min Tu = " << min(Tu.internalField()) << endl;

//    volScalarField alphaHu = alphau + turbulence->muEff()/Prtu;
    volScalarField alphaHu = turbulence->muEff()/Prtu;


    if(!flamelets->assumeMixingLine())
    {
        minrhou = min(rhou.internalField()).value();
        maxrhou = max(rhou.internalField()).value();
        minhu = min(hu.internalField()).value();
        maxhu = max(hu.internalField()).value();
        reduce(maxhu, maxOp<scalar>());
        reduce(maxrhou, maxOp<scalar>());
        reduce(minhu, minOp<scalar>());
        reduce(minrhou, minOp<scalar>());

        if(verbose)
        {
            Info << "Internal field, pre huEqn: hu max = " << maxhu << ", hu min = " << minhu << ", rhou max = " << maxrhou << ", rhou min = " << minrhou << endl;
            Info << "no mix, pre hu: max = " << max(hu).value() << ", min = " << min(hu).value() << endl;
        }
        
//        alphaTu = thermo.alpha() + turbulence->muEff()/Prtu;
//        alphaTu.correctBoundaryConditions();

//        alphaTu.internalField() = turbulence->alphaEff()().internalField();

//        alphaTu.internalField() = thermophysicalTransport->alphaEff()().internalField();

        volScalarField alphaEffCopy = thermophysicalTransport->alphaEff()();     
        
        if(verbose)
        {
            Info << "alphaEff: max = " << max(alphaEffCopy).value() << ", min = " << min(alphaEffCopy).value() << endl;  
        }
                 
        forAll(alphaTu, celli)
        {
            alphaTu[celli] = alphaEffCopy[celli];
        }
       
        alphaTu.correctBoundaryConditions();
        
        #ifdef _withSpray
            volScalarField evapForHu
            (
                IOobject
                (
                    "evapForHu",
                    runTime.timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar("zero", dimDensity*dimEnergy/dimMass/dimTime, 0.0),
                zeroGradientFvPatchScalarField::typeName
            );
            
            forAll(evapForHu, celli)
            {
                evapForHu[celli] = rho[celli]/rhou[celli] * parcels.STotEnthalpy()()[celli];
            }
        #endif

        fvScalarMatrix huEqn
        (
            fvm::ddt(rho, hu) + mvConvection->fvmDiv(phi, hu)
            + fvc::ddt(rho, K) + fvc::div(phi, K)
            - (rho/rhou)*dpdt
            
            - fvm::laplacian(alphaTu, hu)
//          - fvm::laplacian(alphaHu, hu)
//          - fvm::laplacian(turbulence->alphaEff(), hu)
            ==
            fvOptions(rho, hu)
            #ifdef _withSpray        
            + evapForHu //rho/rhou * dieselSpray.heatTransferSourceForTotalEnthalpy()
            #endif      
            + rho*(U&g)
            //+ radiation->Sh(thermo, he)
        );
       
        huEqn.solve();
        
        if(verbose)
        {
            Info << "no mix, post hu: max = " << max(hu).value() << ", min = " << min(hu).value() << endl;
        
            minrhou = min(rhou.internalField()).value();
            maxrhou = max(rhou.internalField()).value();
            minhu = min(hu.internalField()).value();
            maxhu = max(hu.internalField()).value();
            reduce(maxhu, maxOp<scalar>());
            reduce(maxrhou, maxOp<scalar>());
            reduce(minhu, minOp<scalar>());
            reduce(minrhou, minOp<scalar>());
        
            Info << "Internal field, post huEqn: hu max = " << maxhu << ", hu min = " << minhu << ", rhou max = " << maxrhou << ", rhou min = " << minrhou << endl;
        }


    }
    else
    {
        
        if(verbose)
        {
            Info << "pre hu: max = " << max(hu).value() << ", min = " << min(hu).value() << endl;
        }
        
//        alphaTu = thermo.alpha() + turbulence->muEff()/Prtu;
//        alphaTu.correctBoundaryConditions();

//        alphaTu.internalField() = turbulence->alphaEff()().internalField();

//        alphaTu.internalField() = thermophysicalTransport->alphaEff()().internalField();
       
        volScalarField alphaEffCopy = thermophysicalTransport->alphaEff()();     
        
        if(verbose)
        {
            Info << "alphaEff: max = " << max(alphaEffCopy).value() << ", min = " << min(alphaEffCopy).value() << endl;  
        }
              
        forAll(alphaTu, celli)
        {
            alphaTu[celli] = alphaEffCopy[celli];
        }
        
        alphaTu.correctBoundaryConditions();

        fvScalarMatrix huEqn
        (
            fvm::ddt(rho, hu) + mvConvection->fvmDiv(phi, hu)
            + fvc::ddt(rho, K) + fvc::div(phi, K)
            - (rho/rhou)*dpdt
            
            - fvm::laplacian(alphaTu, hu)
            //          - fvm::laplacian(alphaHu, hu)
            //          - fvm::laplacian(turbulence->alphaEff(), hu)
            ==
            fvOptions(rho, hu)
            #ifdef _withSpray        
            + fvm::Sp(parcels.Srho(), hu)
            #endif      
            + rho*(U&g)
            //+ radiation->Sh(thermo, he)
        );   
        
        huEqn.solve();
        
        if(verbose)
        {
            Info << "post hu: max = " << max(hu).value() << ", min = " << min(hu).value() << endl;
        }
        
        scalar tMinForHu = 310.0;
        
        if(verbose)
        {
            forAll(Y, kk)
            {
                Info << "Ytracers: " << Y[kk].name() << ", max = " << max(Ytracers[kk]).value() << ", min = " <<  min(Ytracers[kk]).value() << endl;
            }
        }
        
        forAll(rho, celli)
        {

            gasMixtureProperties mixture = 0.0 * gasProperties[0];

            scalarField Yunb(Y.size());
            forAll(Yunb, kk)
            {
                Yunb[kk] = Ytracers[kk][celli];
            }

            forAll(Yunb, ns)
            {
                mixture += Yunb[ns] * gasProperties[ns];
            }

            hu[celli] = max(hu[celli], mixture.Ha(p[celli], tMinForHu));

        }
        
        if(verbose)
        {
            Info << "post hu corr: max = " << max(hu).value() << ", min = " << min(hu).value() << endl;
        }
    }
    
    if(verbose)
    {
        minrhou = min(rhou.internalField()).value();
        maxrhou = max(rhou.internalField()).value();
        minhu = min(hu.internalField()).value();
        maxhu = max(hu.internalField()).value();
        reduce(maxhu, maxOp<scalar>());
        reduce(maxrhou, maxOp<scalar>());
        reduce(minhu, minOp<scalar>());
        reduce(minrhou, minOp<scalar>());


        Info << "1: hu max = " << maxhu << ", hu min = " << minhu << ", rhou max = " << maxrhou << ", rhou min = " << minrhou << endl;
        


        Info << "pre Tu internalField" << endl;
    }
    
    forAll(Tu, celli)
    {
        gasMixtureProperties mixture = 0.0 * gasProperties[0];

        scalarField Yunb(Y.size(), 0.0);
        forAll(Yunb, kk)
        {
            //if(Ytracers[kk][celli] > SMALL)
            {
                Yunb[kk] = Ytracers[kk][celli];
            }
        }
        //Yunb /= sum(Yunb);

        forAll(Yunb, ns)
        {
            mixture += Yunb[ns] * gasProperties[ns];
        }

//        Tu[celli] = mixture.THa(hu[celli], p[celli], Tu[celli]);
        Tu[celli] = mixture.THa(hu[celli], p[celli], 1000.0);
        hu[celli] = mixture.Ha(p[celli], Tu[celli]);

    }

//    Info << "pre Tu correctBoundaryConditions()" << endl;

//    Tu.correctBoundaryConditions();

    //Info << "pre Tu boundaryField()" << endl;
    
    volScalarField::Boundary& hub = hu.boundaryFieldRef();
    volScalarField::Boundary& Tub = Tu.boundaryFieldRef();

    forAll(hu.boundaryField(), patchi)
    {
        const fvPatchScalarField& pTu = Tu.boundaryField()[patchi];
        const fvPatchScalarField& pP = p.boundaryField()[patchi];

        if (pTu.fixesValue())
        {
            forAll(pTu, facei)
            {

                gasMixtureProperties mixture = 0.0 * gasProperties[0];

                scalarField Yunb(Y.size(), 0.0);
                forAll(Yunb, kk)
                {
                    if( Ytracers[kk].boundaryField()[patchi][facei] > SMALL)
                    {
                        Yunb[kk] = Ytracers[kk].boundaryField()[patchi][facei];
                    }
                }
                Yunb /= sum(Yunb);

                forAll(Ytracers, ns)
                {
                    mixture += Yunb[ns] * gasProperties[ns];
                }

                hub[patchi][facei] = mixture.Ha(pP[facei], pTu[facei]);

            }
        }
        else
        {
            forAll(pTu, facei)
            {

                gasMixtureProperties mixture = 0.0 * gasProperties[0];

                scalarField Yunb(Y.size(), 0.0);
                forAll(Yunb, kk)
                {
                    if( Ytracers[kk].boundaryField()[patchi][facei] > SMALL)
                    {
                        Yunb[kk] = Ytracers[kk].boundaryField()[patchi][facei];
                    }
                }
                Yunb /= sum(Yunb);

                forAll(Ytracers, ns)
                {
                    mixture += Yunb[ns] * gasProperties[ns];
                }

                Tub[patchi][facei] = mixture.THa(hub[patchi][facei], pP[facei], 1000.0);

            }
        }
    }

    //Info << "post Tu boundaryField()" << endl;

    hu.correctBoundaryConditions();

    //Pout << "Processor, max TU = " << max(Tu.internalField()) << ", min TU = " << min(Tu.internalField()) << endl;
    //Pout << "Processor, max TU fromh = " << max(Tufromh) << ", min Tfromh = " << min(Tufromh) << endl;

    forAll(rhou, celli)
    {
        gasMixtureProperties mixture = 0.0 * gasProperties[0];

        scalarField Yunb(Y.size());
        forAll(Yunb, kk)
        {
            Yunb[kk] = Ytracers[kk][celli];
        }

        forAll(Yunb, ns)
        {
            mixture += Yunb[ns] * gasProperties[ns];
        }

        rhou[celli] = mixture.rho(p[celli], Tu[celli]);
        alphau[celli] = mixture.alphah(p[celli], Tu[celli]);
        muu[celli] = mixture.mu(p[celli], Tu[celli]);
        Cpu[celli] = mixture.Cp(p[celli], Tu[celli]);
        kappau[celli] = mixture.kappa(p[celli], Tu[celli]);
    }


    forAll(rhou.boundaryField(), patchi)
    {

        forAll(rhou.boundaryField()[patchi], facei)
        {

            gasMixtureProperties mixture = 0.0 * gasProperties[0];

            scalarField Yunb(Y.size());
            forAll(Yunb, kk)
            {
                Yunb[kk] = Ytracers[kk].boundaryField()[patchi][facei];
            }

            forAll(Yunb, ns)
            {
                mixture += Yunb[ns] * gasProperties[ns];
            }

            rhoub[patchi][facei] = mixture.rho(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
            alphaub[patchi][facei] = mixture.alphah(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
            muub[patchi][facei] = mixture.mu(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
            Cpub[patchi][facei] = mixture.Cp(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);            
            kappaub[patchi][facei] = mixture.kappa(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
        }

    }

    rhou.correctBoundaryConditions();
    
    Info << "rhou max = " << max(rhou).value() << ", rhou min = " << min(rhou).value() << endl;
    Info << "rho max = " << max(rho).value() << ", rho min = " << min(rho).value() << endl;
    Info << "Post hu Eqn: max Tu = " << max(Tu).value() << ", min Tu = " << min(Tu).value() << endl;

    forAll(tuCut, celli)
    {        
        tuCut[celli] = max(Tu[celli], flamelets->tMinForLibrary());
    }

    if(verbose)
    {
        minrhou = min(rhou.internalField()).value();
        maxrhou = max(rhou.internalField()).value();
        minhu = min(hu.internalField()).value();
        maxhu = max(hu.internalField()).value();
        reduce(maxhu, maxOp<scalar>());
        reduce(maxrhou, maxOp<scalar>());
        reduce(minhu, minOp<scalar>());
        reduce(minrhou, minOp<scalar>());

        Info << "2: hu max = " << maxhu << ", hu min = " << minhu << ", rhou max = " << maxrhou << ", rhou min = " << minrhou << endl;
    }
