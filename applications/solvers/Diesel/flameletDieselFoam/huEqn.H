    scalar minrhou = min(rhou.internalField()).value();
    scalar maxrhou = max(rhou.internalField()).value();
    scalar minhu = min(hu.internalField()).value();
    scalar maxhu = max(hu.internalField()).value();
    reduce(maxhu, maxOp<scalar>());
    reduce(maxrhou, maxOp<scalar>());
    reduce(minhu, minOp<scalar>());
    reduce(minrhou, minOp<scalar>());

    Info << "update rhou, max p = " << max(p).value() << ", min p = " << min(p).value() << ", max Tu = " << max(Tu).value() << ", min Tu = " << min(Tu).value() << endl;
    forAll(Ytracers, kk)
    {
        Info << Ytracers[kk].name() << ", max = " << max(Ytracers[kk]).value() << ", min = " << min(Ytracers[kk]).value()  << endl;
    }

    //Info << "cells" << endl;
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
            mixture += Yunb[ns] * gasProperties[ns];///gasProperties[ns].W()*gasProperties[ns];
        }

        rhou[celli] = mixture.rho(p[celli], Tu[celli]);

    }

    Info << "boundary" << endl;
    volScalarField::Boundary& rhoub = rhou.boundaryFieldRef();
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
                mixture += Yunb[ns] * gasProperties[ns];///gasProperties[ns].W()*gasProperties[ns];
            }

            rhoub[patchi][facei] = mixture.rho(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);

        }

    }

    rhou.correctBoundaryConditions();

    Info << "rhou max = " << max(rhou).value() << ", rhou min = " << min(rhou).value() << endl;
    Info << "rho max = " << max(rho).value() << ", rho min = " << min(rho).value() << endl;
    //Info << "Pre hu Eqn = " << max(Tu).value() << ", min Tu = " << min(Tu).value() << endl;

    //Info << "dpdt source min = " << max(rho/rhou*DpDt).value() << ", dpdt source max = " << min(rho/rhou*DpDt).value() << endl;

//    Pout << "Pre hu Eqn = " << max(Tu.internalField()) << ", min Tu = " << min(Tu.internalField()) << endl;
//
    alphaTu = (alphau + turbulence->muEff()/Prtu); 

    alphaTu.correctBoundaryConditions();
    

    if(!flamelets->assumeMixingLine())
    {
           
        Info << "pre hu: max = " << max(hu).value() << ", min = " << min(hu).value() << endl;                
        volScalarField alphaTuCheck = alphaTu; 
        Info << "CpCv" << endl;                
        volScalarField CpByCvu = Cpu/Cvu; 

        Info << "alphaEffTurb" << endl;                
        volScalarField alphaEffTurb =  thermophysicalTransport->alphaEff();


        Info << "evapForHu" << endl;                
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

        Info << "evapForHu IF" << endl;                        
        forAll(evapForHu, celli)
        {
            evapForHu[celli] = rho[celli]/rhou[celli] * parcels.STotEnthalpy()()[celli] + (rho[celli]/rhou[celli] * DpDt[celli]);
        }
                
        Info << "alphaTu == alphaEffTurb" << endl;                        
        alphaTu == alphaEffTurb;


/*        
        forAll(alphaTuCheck.boundaryField(), patchi)
        {
            Info << "Patch is : " << mesh.boundary()[patchi].name() 
                    << ", max alphaEff = " << max(alphaTuCheck.boundaryField()[patchi]) 
                    << ", min alphaEff = " << min(alphaTuCheck.boundaryField()[patchi]) << endl;

            Info << "Patch is : " << mesh.boundary()[patchi].name() 
                    << ", max CpByCvu = " << max(CpByCvu.boundaryField()[patchi]) 
                    << ", min CpByCvu = " << min(CpByCvu.boundaryField()[patchi]) << endl;
        }

        Pout << "max alphaTu = " << max(alphaTu.internalField()) << endl;        
*/
        

        Info << "forAll(alphaTu, celli)" << endl;                        
                        
        forAll(alphaTu, celli)
        {
            alphaTu[celli] *=   CpByCvu[celli];      
        }   
        
        Info << "volScalarField::Boundary& alphaTub" << endl;                                
        volScalarField::Boundary& alphaTub = alphaTu.boundaryFieldRef();
        forAll(alphaTub, patchi)
        {
            forAll(alphaTub[patchi], facei)
            {
                alphaTub[patchi][facei] *= CpByCvu.boundaryField()[patchi][facei];
            }
        }
        
        Info << "pre huEqn" << endl;                                                        
        fvScalarMatrix huEqn
        (
            fvm::ddt(rho, hu)
          + mvConvection->fvmDiv(phi, hu)
//          - fvm::laplacian(turbulence->alphaEff(), hu)
//          - fvm::laplacian( Cpu/Cvu *alphaTu, hu)
          - fvm::laplacian(alphaTu, hu)
         ==
          evapForHu//  rho/rhou * parcels.STotEnthalpy() +
          // (rho/rhou * DpDt)
        );
        huEqn.solve();
        Info << "post hu: max = " << max(hu).value() << ", min = " << min(hu).value() << endl;

    }
    else
    {



        //Info << "pre hu: max = " << max(hu).value() << ", min = " << min(hu).value() << endl;

        solve
        (
            fvm::ddt(rho, hu)
          + mvConvection->fvmDiv(phi, hu)
//          - fvm::laplacian(turbulence->alphaEff(), hu)
//          - fvm::laplacian(Cpu/Cvu*alphaTu, hu)
          - fvm::laplacian(alphaTu, hu)
          ==
            fvm::Sp(parcels.Srho(), hu)
            + (rho/rhou * DpDt)
        );
        Info << "post hu: max = " << max(hu).value() << ", min = " << min(hu).value() << endl;

        scalar tMinForHu = 310.0;

        forAll(Y, kk)
        {
            Info << "Ytracers: " << Y[kk].name() << ", max = " << max(Ytracers[kk]).value() << ", min = " <<  min(Ytracers[kk]).value() << endl;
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
                mixture += Yunb[ns] * gasProperties[ns];///gasProperties[ns].W()*gasProperties[ns];
            }
            
            hu[celli] = max(hu[celli], mixture.Ha(p[celli], tMinForHu));

        }

        //Info << "post hu corr: max = " << max(hu).value() << ", min = " << min(hu).value() << endl;

    }

    minrhou = min(rhou.internalField()).value();
    maxrhou = max(rhou.internalField()).value();
    minhu = min(hu.internalField()).value();
    maxhu = max(hu.internalField()).value();
    reduce(maxhu, maxOp<scalar>());
    reduce(maxrhou, maxOp<scalar>());
    reduce(minhu, minOp<scalar>());
    reduce(minrhou, minOp<scalar>());

    //if(max(Sevap).value() > SMALL)
    {
        Info << "1, hu max = " << maxhu << ", hu min = " << minhu << ", rhou max = " << maxrhou << ", rhou min = " << minrhou << endl;
    }


    Info << "pre Tu internalField" << endl;    
    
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
            mixture += Yunb[ns] * gasProperties[ns]; ///gasProperties[ns].W()*gasProperties[ns];
        }

//        Tu[celli] = mixture.THa(hu[celli], p[celli], Tu[celli]);
        Tu[celli] = mixture.THa(hu[celli], p[celli], 1000.0);
        hu[celli] = mixture.Ha(p[celli], Tu[celli]);

    }

    Info << "pre Tu correctBoundaryConditions()" << endl;    

//    Tu.correctBoundaryConditions();

    Info << "pre Tu boundaryField()" << endl;    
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
                    mixture += Yunb[ns] * gasProperties[ns]; /// gasProperties[ns].W() * gasProperties[ns];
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
                    mixture += Yunb[ns] * gasProperties[ns]; /// gasProperties[ns].W() * gasProperties[ns];
                }

                Tub[patchi][facei] = mixture.THa(hub[patchi][facei], pP[facei], 1000.0);

            }
        }
    }

    Info << "post Tu boundaryField()" << endl;    
    
    hu.correctBoundaryConditions();

//    Pout << "Processor, max TU = " << max(Tu.internalField()) << ", min TU = " << min(Tu.internalField()) << endl;
//    Pout << "Processor, max TU fromh = " << max(Tufromh) << ", min Tfromh = " << min(Tufromh) << endl;

    forAll(rhou, celli)
    {
        gasMixtureProperties mixture = 0.0 * gasProperties[0];

/*
        scalarField Yunb(Y.size());
        forAll(Yunb, kk)
        {
            Yunb[kk] = Ytracers[kk][celli];
        }
*/

        forAll(Ytracers, ns)
        {
            mixture += Ytracers[ns][celli] *gasProperties[ns]; ///gasProperties[ns].W()*gasProperties[ns];
        }

        rhou[celli] = mixture.rho(p[celli], Tu[celli]);
        alphau[celli] = mixture.alphah(p[celli], Tu[celli]); 
        muu[celli] = mixture.mu(p[celli], Tu[celli]);
        Cpu[celli] = mixture.Cp(p[celli], Tu[celli]);
        Cvu[celli] = mixture.Cv(p[celli], Tu[celli]);

    }

    volScalarField::Boundary& alphaub = alphau.boundaryFieldRef();
    volScalarField::Boundary& muub = muu.boundaryFieldRef();
    volScalarField::Boundary& Cpub = Cpu.boundaryFieldRef();
    volScalarField::Boundary& Cvub = Cvu.boundaryFieldRef();
    
    forAll(rhou.boundaryField(), patchi)
    {

        forAll(rhou.boundaryField()[patchi], facei)
        {

            gasMixtureProperties mixture = 0.0 * gasProperties[0];

/*
            scalarField Yunb(Y.size());
            forAll(Yunb, kk)
            {
                Yunb[kk] = Ytracers[kk].boundaryField()[patchi][facei];
            }
*/
            forAll(Ytracers, ns)
            {
                mixture += Ytracers[ns].boundaryField()[patchi][facei] * gasProperties[ns];///gasProperties[ns].W()*gasProperties[ns];
            }

            rhoub[patchi][facei] = mixture.rho(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
            
            alphaub[patchi][facei] = mixture.alphah(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
            
            muub[patchi][facei] = mixture.mu(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
            
            Cpub[patchi][facei] = mixture.Cp(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
            
            Cvub[patchi][facei] = mixture.Cv(p.boundaryField()[patchi][facei], Tu.boundaryField()[patchi][facei]);
        }

    }

    rhou.correctBoundaryConditions();

//    Info << "max rhou = " << max(rhou.internalField()) << ", min rhou = " << min(rhou.internalField()) << endl;
//    Info << "max rho = " << max(rho.internalField()) << ", min rho = " << min(rho.internalField()) << endl;

    forAll(tuCut, celli)
    {
        tuCut[celli] = max(Tu[celli], flamelets->tMinForLibrary());
    }

    minrhou = min(rhou.internalField()).value();
    maxrhou = max(rhou.internalField()).value();
    minhu = min(hu.internalField()).value();
    maxhu = max(hu.internalField()).value();
    reduce(maxhu, maxOp<scalar>());
    reduce(maxrhou, maxOp<scalar>());
    reduce(minhu, minOp<scalar>());
    reduce(minrhou, minOp<scalar>());

    if(max(parcels.Srho()).value() > SMALL)
    {
        Info << "2, hu max = " << maxhu << ", hu min = " << minhu << ", rhou max = " << maxrhou << ", rhou min = " << minrhou << endl;
    }
