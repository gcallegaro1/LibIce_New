    {
        scalar minrhouFresh = min(rhouFresh.internalField()).value();
        scalar maxrhouFresh = max(rhouFresh.internalField()).value();
        scalar minhuFresh = min(huFresh.internalField()).value();
        scalar maxhuFresh = max(huFresh.internalField()).value();
        reduce(maxhuFresh, maxOp<scalar>());
        reduce(maxrhouFresh, maxOp<scalar>());
        reduce(minhuFresh, minOp<scalar>());
        reduce(minrhouFresh, minOp<scalar>());
        
        /*
        if(max(Sevap).value() > SMALL)
        {
            Info << "1, huFresh max = " << maxhuFresh << ", huFresh min = " << minhuFresh << ", rhouFresh max = " << maxrhouFresh << ", rhouFresh min = " << minrhouFresh << endl;
        }
        */


        Info << "update rhouFresh, max p = " << max(p).value() << ", min p = " << min(p).value() << ", max TuFresh = " << max(TuFresh).value() << ", min TuFresh = " << min(TuFresh).value() << endl;
        
        forAll(Ytracers, kk)
        {
            Info << Ytracers[kk].name() << ", max = " << max(Ytracers[kk]).value() << ", min = " << min(Ytracers[kk]).value()  << endl;
        }

        Info << "cells" << endl;

        forAll(rhouFresh, celli)
        {
            gasMixtureProperties mixture = 0.0 * gasProperties[0];

            scalarField Yunb(Y.size());
            forAll(Yunb, kk)
            {
                Yunb[kk] = Ytracers[kk][celli];
            }

            forAll(Yunb, ns)
            {
                mixture += Yunb[ns]/gasProperties[ns].W()*gasProperties[ns];
            }

            rhouFresh[celli] = mixture.rho(p[celli], TuFresh[celli]);
            alphauFresh[celli] = mixture.alphah(p[celli], TuFresh[celli]);
            muuFresh[celli] = mixture.mu(p[celli], TuFresh[celli]);
            CpuFresh[celli] = mixture.Cp(p[celli], TuFresh[celli]);

        }

        Info << "boundary" << endl;
        
        volScalarField::Boundary& brhouF = rhouFresh.boundaryFieldRef();
        volScalarField::Boundary& balphauF = alphauFresh.boundaryFieldRef();
        volScalarField::Boundary& bmuuF = muuFresh.boundaryFieldRef();
        volScalarField::Boundary& bCpuF = CpuFresh.boundaryFieldRef();

        forAll(rhouFresh.boundaryField(), patchi)
        {

            forAll(rhouFresh.boundaryField()[patchi], facei)
            {

                gasMixtureProperties mixture = 0.0 * gasProperties[0];

                scalarField Yunb(Y.size());
                forAll(Yunb, kk)
                {
                    Yunb[kk] = Ytracers[kk].boundaryField()[patchi][facei];
                }

                forAll(Yunb, ns)
                {
                    mixture += Yunb[ns]/gasProperties[ns].W()*gasProperties[ns];
                }

                brhouF[patchi][facei] = mixture.rho(p.boundaryField()[patchi][facei], TuFresh.boundaryField()[patchi][facei]);
                balphauF[patchi][facei] = mixture.alphah(p.boundaryField()[patchi][facei], TuFresh.boundaryField()[patchi][facei]);
                bmuuF[patchi][facei] = mixture.mu(p.boundaryField()[patchi][facei], TuFresh.boundaryField()[patchi][facei]);
                bCpuF[patchi][facei] = mixture.Cp(p.boundaryField()[patchi][facei], TuFresh.boundaryField()[patchi][facei]);

            }

        }

        rhouFresh.correctBoundaryConditions();

        Info << "rhouFresh max = " << max(rhouFresh).value() << ", rhouFresh min = " << min(rhouFresh).value() << endl;
        Info << "rho max = " << max(rho).value() << ", rho min = " << min(rho).value() << endl;
        Info << "Pre huFresh Eqn = " << max(TuFresh).value() << ", min TuFresh = " << min(TuFresh).value() << endl;

        Info << "dpdt source min = " << max(rho/rhouFresh*DpDt).value() << ", dpdt source max = " << min(rho/rhouFresh*DpDt).value() << endl;

    //    Pout << "Pre huFresh Eqn = " << max(TuFresh.internalField()) << ", min TuFresh = " << min(TuFresh.internalField()) << endl;
        
    //    volScalarField alphahuFresh = alphauFresh + turbulence->muEff()/Prtu; 
        volScalarField alphahuFresh = turbulence->muEff()/Prtu; 


        if(!flamelets->assumeMixingLine())
        {
        
            minrhouFresh = min(rhouFresh.internalField()).value();
            maxrhouFresh = max(rhouFresh.internalField()).value();
            minhuFresh = min(huFresh.internalField()).value();
            maxhuFresh = max(huFresh.internalField()).value();
            reduce(maxhuFresh, maxOp<scalar>());
            reduce(maxrhouFresh, maxOp<scalar>());
            reduce(minhuFresh, minOp<scalar>());
            reduce(minrhouFresh, minOp<scalar>());

            Info << "Internal field, pre huFreshEqn , huFresh max = " << maxhuFresh << ", huFresh min = " << minhuFresh << ", rhouFresh max = " << maxrhouFresh << ", rhouFresh min = " << minrhouFresh << endl;

            
            Info << "no mix, pre huFresh: max = " << max(huFresh).value() << ", min = " << min(huFresh).value() << endl;

            alphaTu = (alphau + turbulence->muEff()/Prtu); 

            alphaTu.correctBoundaryConditions();

            volScalarField evapForHu
            (
                IOobject
                (
                    "evapForHu",
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar("zero", dimDensity*dimEnergy/dimMass/dimTime, 0.0),
                zeroGradientFvPatchScalarField::typeName
            );
            
            Info << "post evapForHu, 1" << endl;

            #ifdef _withSpray            
            volScalarField::Internal STotE = parcels.STotEnthalpy()();
            
            forAll(evapForHu, celli)
            {
                evapForHu[celli] = rho[celli]/rhou[celli] * STotE[celli] + (rho[celli]/rhou[celli] * DpDt[celli]);
            }
            
            #else
            
            forAll(evapForHu, celli)
            {
                evapForHu[celli] = (rho[celli]/rhou[celli] * DpDt[celli]);
            }
            
            #endif

            
            solve
            (
                fvm::ddt(rho, huFresh)
              + mvConvection->fvmDiv(phi, huFresh)
              + thermophysicalTransport->divq(huFresh)
             ==
                evapForHu    
            );

            Info << "no mix, post huFresh: max = " << max(huFresh).value() << ", min = " << min(huFresh).value() << endl;

            minrhouFresh = min(rhouFresh.internalField()).value();
            maxrhouFresh = max(rhouFresh.internalField()).value();
            minhuFresh = min(huFresh.internalField()).value();
            maxhuFresh = max(huFresh.internalField()).value();
            reduce(maxhuFresh, maxOp<scalar>());
            reduce(maxrhouFresh, maxOp<scalar>());
            reduce(minhuFresh, minOp<scalar>());
            reduce(minrhouFresh, minOp<scalar>());

            Info << "Internal field, post huFreshEqn , huFresh max = " << maxhuFresh << ", huFresh min = " << minhuFresh << ", rhouFresh max = " << maxrhouFresh << ", rhouFresh min = " << minrhouFresh << endl;



        }
        else
        {

            volScalarField evapForhuFresh
            (
                IOobject
                (
                    "evapForhuFresh",
                    runTime.timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar("zero", dimDensity*dimEnergy/dimMass/dimTime, 0.0),
                zeroGradientFvPatchScalarField::typeName
            );

            Info << "pre huFresh: max = " << max(huFresh).value() << ", min = " << min(huFresh).value() << endl;

            solve
            (
                fvm::ddt(rho, huFresh)
              + mvConvection->fvmDiv(phi, huFresh)
              + thermophysicalTransport->divq(huFresh)
             ==
                (rho/rhou * DpDt)
                #ifdef _withSpray
                + fvm::Sp(parcels.Srho(), hu)
                #endif
            );
            Info << "post huFresh: max = " << max(huFresh).value() << ", min = " << min(huFresh).value() << endl;

            scalar tMinForhuFresh = 310.0;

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
                    mixture += Yunb[ns]*gasProperties[ns];
                }
                
                huFresh[celli] = max(huFresh[celli], mixture.Ha(p[celli], tMinForhuFresh));

            }

            Info << "post huFresh corr: max = " << max(huFresh).value() << ", min = " << min(huFresh).value() << endl;

        }

        minrhouFresh = min(rhouFresh.internalField()).value();
        maxrhouFresh = max(rhouFresh.internalField()).value();
        minhuFresh = min(huFresh.internalField()).value();
        maxhuFresh = max(huFresh.internalField()).value();
        reduce(maxhuFresh, maxOp<scalar>());
        reduce(maxrhouFresh, maxOp<scalar>());
        reduce(minhuFresh, minOp<scalar>());
        reduce(minrhouFresh, minOp<scalar>());

        /*
        if(max(Sevap).value() > SMALL)
        {
            Info << "1, huFresh max = " << maxhuFresh << ", huFresh min = " << minhuFresh << ", rhouFresh max = " << maxrhouFresh << ", rhouFresh min = " << minrhouFresh << endl;
        }
        */


        Info << "pre TuFresh internalField" << endl;    
        
        forAll(TuFresh, celli)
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
                mixture += Yunb[ns]/gasProperties[ns].W()*gasProperties[ns];
            }

    //        TuFresh[celli] = mixture.THa(huFresh[celli], p[celli], TuFresh[celli]);
            TuFresh[celli] = mixture.THa(huFresh[celli], p[celli], 1000.0);
            huFresh[celli] = mixture.Ha(p[celli], TuFresh[celli]);

        }

        Info << "pre TuFresh correctBoundaryConditions()" << endl;    

    //    TuFresh.correctBoundaryConditions();

        Info << "pre TuFresh boundaryField()" << endl;    

        volScalarField::Boundary& bhuF = huFresh.boundaryFieldRef();
        volScalarField::Boundary& bTuF = TuFresh.boundaryFieldRef();

        forAll(huFresh.boundaryField(), patchi)
        {
            const fvPatchScalarField& phuFresh = huFresh.boundaryField()[patchi];
            const fvPatchScalarField& pTu = TuFresh.boundaryField()[patchi];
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
                        mixture += Yunb[ns] / gasProperties[ns].W() * gasProperties[ns];
                    }

                    bhuF[patchi][facei] = mixture.Ha(pP[facei], 1000.0);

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
                        mixture += Yunb[ns] / gasProperties[ns].W() * gasProperties[ns];
                    }

                    bTuF[patchi][facei] = mixture.THa(phuFresh[facei], pP[facei], 1000.0);

                }
            }
        }

        Info << "post TuFresh boundaryField()" << endl;    
        
        huFresh.correctBoundaryConditions();

        Pout << "Processor, max TU = " << max(TuFresh.internalField()) << ", min TU = " << min(TuFresh.internalField()) << endl;
        Pout << "Processor, max TU fromh = " << max(Tufromh) << ", min Tfromh = " << min(Tufromh) << endl;

        forAll(rhouFresh, celli)
        {
            gasMixtureProperties mixture = 0.0 * gasProperties[0];

            scalarField Yunb(Y.size());
            forAll(Yunb, kk)
            {
                Yunb[kk] = Ytracers[kk][celli];
            }

            forAll(Yunb, ns)
            {
                mixture += Yunb[ns]/gasProperties[ns].W()*gasProperties[ns];
            }

            rhouFresh[celli] = mixture.rho(p[celli], TuFresh[celli]);
            alphauFresh[celli] = mixture.alphah(p[celli], TuFresh[celli]);
            muuFresh[celli] = mixture.mu(p[celli], TuFresh[celli]);
            CpuFresh[celli] = mixture.Cp(p[celli], TuFresh[celli]);
            kappau[celli] = mixture.kappa(p[celli], TuFresh[celli]);        
        }

        //volScalarField::Boundary& brhouF = rhouFresh.boundaryFieldRef();
        //volScalarField::Boundary& balphauF = alphauFresh.boundaryFieldRef();
        //volScalarField::Boundary& bmuuF = muuFresh.boundaryFieldRef();
        //volScalarField::Boundary& bCpuF = CpuFresh.boundaryFieldRef();

        forAll(rhouFresh.boundaryField(), patchi)
        {

            forAll(rhouFresh.boundaryField()[patchi], facei)
            {

                gasMixtureProperties mixture = 0.0 * gasProperties[0];

                scalarField Yunb(Y.size());
                forAll(Yunb, kk)
                {
                    Yunb[kk] = Ytracers[kk].boundaryField()[patchi][facei];
                }

                forAll(Yunb, ns)
                {
                    mixture += Yunb[ns]/gasProperties[ns].W()*gasProperties[ns];
                }

                brhouF[patchi][facei] = mixture.rho(p.boundaryField()[patchi][facei], TuFresh.boundaryField()[patchi][facei]);
                balphauF[patchi][facei] = mixture.alphah(p.boundaryField()[patchi][facei], TuFresh.boundaryField()[patchi][facei]);
                bmuuF[patchi][facei] = mixture.mu(p.boundaryField()[patchi][facei], TuFresh.boundaryField()[patchi][facei]);
                bCpuF[patchi][facei] = mixture.Cp(p.boundaryField()[patchi][facei], TuFresh.boundaryField()[patchi][facei]);

            }

        }

        rhouFresh.correctBoundaryConditions();

        Info << "max rhouFresh = " << max(rhouFresh.internalField()) << ", min rhouFresh = " << min(rhouFresh.internalField()) << endl;
        Info << "max rho = " << max(rho.internalField()) << ", min rho = " << min(rho.internalField()) << endl;

        forAll(tuCut, celli)
        {
            tuCut[celli] = max(TuFresh[celli], flamelets->tMinForLibrary());
        }

        minrhouFresh = min(rhouFresh.internalField()).value();
        maxrhouFresh = max(rhouFresh.internalField()).value();
        minhuFresh = min(huFresh.internalField()).value();
        maxhuFresh = max(huFresh.internalField()).value();
        reduce(maxhuFresh, maxOp<scalar>());
        reduce(maxrhouFresh, maxOp<scalar>());
        reduce(minhuFresh, minOp<scalar>());
        reduce(minrhouFresh, minOp<scalar>());


    }        
