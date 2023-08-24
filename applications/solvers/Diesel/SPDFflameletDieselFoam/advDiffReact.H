label tmpSolverPerfDebug = solverPerformance::debug;
solverPerformance::debug = 0;

for(label nf = 0; nf < nStochasticFields; nf++)
{

    Info << "Solving advection, diffusion, reaction and mixing for field " << nf << endl;

    volScalarField diffusionYi = thermo.mu() + rSct * turbulence->mut();

    volScalarField& rhoi = SPDFrho[nf];
    volScalarField& rhoui = SPDFrhou[nf];
    volScalarField& Zi = SPDFZ[nf];

    fvScalarMatrix ZEqn
    (
        fvm::ddt(rho, Zi)
      + mvConvection->fvmDiv(phi, Zi)
      - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), Zi)
      ==
        fvOptions(rho, Zi)
      #ifdef _withSpray
      + parcels.Srho()
      #endif
    );

    ZEqn.solve("Yi");

    Zi.max(0.0);

    #ifdef _dualFuelDualTable



    volScalarField::Internal SrhoFuel1
    (
        IOobject
        (
            "SrhoFuel1",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimensionSet(1, -3, -1, 0, 0), 0.0)
    );

    forAll(fuel1Index, f1i)
    {
        SrhoFuel1 += parcels.Srho(fuel1Index[f1i]);
    }

    fvScalarMatrix ZFuel1Eqn
    (
        fvm::ddt(rho, SPDFZFuel1[nf])
      + mvConvection->fvmDiv(phi, SPDFZFuel1[nf])
      - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), SPDFZFuel1[nf])
      ==
        fvOptions(rho, SPDFZFuel1[nf])
    #ifdef _withSpray
       + SrhoFuel1
    #endif
    );

    ZFuel1Eqn.solve("Yi");

    volScalarField::Internal SrhoFuel2
    (
        IOobject
        (
                "SrhoFuel2",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimensionSet(1, -3, -1, 0, 0), 0.0)
    );

    forAll(fuel2Index, f2i)
    {
        SrhoFuel2 += parcels.Srho(fuel2Index[f2i]);
    }

    fvScalarMatrix ZFuel2Eqn
    (
        fvm::ddt(rho, SPDFZFuel2[nf])
      + mvConvection->fvmDiv(phi, SPDFZFuel2[nf])
      - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), SPDFZFuel2[nf])
      ==
        fvOptions(rho, SPDFZFuel2[nf])
    #ifdef _withSpray
      + SrhoFuel2
    #endif
    );

    ZFuel2Eqn.solve("Yi");


    #endif

    volScalarField& ci = SPDFc[nf];

    volScalarField& pvSci = spdfPvS[nf];

    solve
    (
        fvm::ddt(rho, ci)
      + mvConvection->fvmDiv(phi, ci)
      - fvm::laplacian(diffusionYi, ci)
      ==
        pvSci
        ,
        "Yi"
    );

//    Info << "max c = " << max(ci).value() << ", min c = " << min(ci).value() << endl;

    ci.max(0.0);
//    ci.min(1.0);


//    volScalarField& Tthermo =  SPDFT[nf];
//    volScalarField& SPDFTui =  SPDFTu[nf];

//    #include "updateSPDFComposition.H"

    //Info << "update SPDF composition" << endl;

    //Info << "hi" << endl;
    volScalarField& hi = SPDFh[nf];

    //Info << "max SPDFh = " << max(SPDFh[nf]).value() << ", min = " << min(SPDFh[nf]).value() << endl;

    //Info << "hEqn" << endl;
    fvScalarMatrix hEqn
    (
        fvm::ddt(rho, hi)
      + mvConvection->fvmDiv(phi, hi)
      + thermophysicalTransport->divq(hi)
     ==
       DpDt
     + parcels.STotEnthalpy()
    );

    //Info << "pre h solve" << endl;

    hEqn.solve("hs");

    //Info << "h solved" << endl;

    {

        // update unburned enthalpy .. mix or no mix...

        volScalarField& hui = SPDFhu[nf];
        volScalarField& rhoui = SPDFrhou[nf];

        /*
        scalar minrhou = min(rhoui.internalField()).value();
        scalar maxrhou = max(rhoui.internalField()).value();
        scalar minhu = min(hui.internalField()).value();
        scalar maxhu = max(hui.internalField()).value();
        reduce(maxhu, maxOp<scalar>());
        reduce(maxrhou, maxOp<scalar>());
        reduce(minhu, minOp<scalar>());
        reduce(minrhou, minOp<scalar>());

        Info    << "update rhou, max p = " << max(p).value() << ", min p = " << min(p).value()
                << ", max Tu = " << max(SPDFTu[nf]).value() << ", min Tu = " << min(SPDFTu[nf]).value() << endl;
        */
        /*
        forAll(SPDFYtracers[nf], kk)
        {
            Info << SPDFYtracers[nf][kk].name() << ", max = " << max(SPDFYtracers[nf][kk]).value() << ", min = " << min(SPDFYtracers[nf][kk]).value()  << endl;
        }
        */

        //Info << "cells" << endl;

        /*

        forAll(rhou, celli)
        {

            gasMixtureProperties mixture = 0.0 * gasProperties[0];

            scalarField Yunb(Y.size());
            forAll(Yunb, kk)
            {
                Yunb[kk] = SPDFYtracers[nf][kk][celli];
            }

            forAll(Yunb, nf)
            {
                mixture += Yunb[nf] * gasProperties[nf];///gasProperties[nf].W()*gasProperties[nf];
            }

            rhoui[celli] = mixture.rho(p[celli], SPDFTu[nf][celli]);

        }

        Info << "boundary" << endl;
        volScalarField::Boundary& rhoub = rhoui.boundaryFieldRef();
        forAll(rhoui.boundaryField(), patchi)
        {

            forAll(rhoui.boundaryField()[patchi], facei)
            {

                gasMixtureProperties mixture = 0.0 * gasProperties[0];

                scalarField Yunb(Y.size());
                forAll(Yunb, kk)
                {
                    Yunb[kk] = SPDFYtracers[nf][kk].boundaryField()[patchi][facei];
                }

                forAll(Yunb, nf)
                {
                    mixture += Yunb[nf] * gasProperties[nf];///gasProperties[nf].W()*gasProperties[nf];
                }

                rhoub[patchi][facei] = mixture.rho(p.boundaryField()[patchi][facei], SPDFTu[nf].boundaryField()[patchi][facei]);

            }

        }

        rhoui.correctBoundaryConditions();

        Info << "rhou max = " << max(rhoui).value() << ", rhou min = " << min(rhoui).value() << endl;
        Info << "rho max = " << max(rho).value() << ", rho min = " << min(rho).value() << endl;
        */

        #ifdef _dualFuelDualTable
        if(!flamelets.assumeMixingLine())
        #else
        if(!flamelets->assumeMixingLine())
        #endif
        {

            //Info << "pre hu: max = " << max(hu).value() << ", min = " << min(hu).value() << endl;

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

            //Info << "post evapForHu, 1" << endl;

            volScalarField::Internal STotE = parcels.STotEnthalpy()();

            forAll(evapForHu, celli)
            {
                evapForHu[celli] = rho[celli]/rhou[celli] * STotE[celli] + (rho[celli]/rhou[celli] * DpDt[celli]);
            }

            //Info << "post evapForHu, 2" << endl;


            //Info << "pre eqn" << endl;

            fvScalarMatrix huEqn
            (
                fvm::ddt(rho, hui)
              + mvConvection->fvmDiv(phi, hui)
              + thermophysicalTransport->divq(hui)
             ==
              evapForHu
            );

            //Info << "post eqn" << endl;
            huEqn.solve("hu");
            //Info << "post hu: max = " << max(hui).value() << ", min = " << min(hu).value() << endl;

        }
        else
        {

            solve
            (
                fvm::ddt(rho, hui)
              + mvConvection->fvmDiv(phi, hui)
              + thermophysicalTransport->divq(hui)
              ==
                fvm::Sp(parcels.Srho(), hui)
                + (rho/rhoui * DpDt)
                ,
                "hu"
            );

            //Info << "post hu: max = " << max(hui).value() << ", min = " << min(hui).value() << endl;

            /*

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

                forAll(Yunb, nf)
                {
                    mixture += Yunb[nf] * gasProperties[nf];///gasProperties[nf].W()*gasProperties[nf];
                }

                hui[celli] = max(hui[celli], mixture.Ha(p[celli], tMinForHu));

            }

            */

        }
        /*
        minrhou = min(rhoui.internalField()).value();
        maxrhou = max(rhoui.internalField()).value();
        minhu = min(hui.internalField()).value();
        maxhu = max(hui.internalField()).value();
        reduce(maxhu, maxOp<scalar>());
        reduce(maxrhou, maxOp<scalar>());
        reduce(minhu, minOp<scalar>());
        reduce(minrhou, minOp<scalar>());

        //if(max(Sevap).value() > SMALL)
        {
            Info << "1, hu max = " << maxhu << ", hu min = " << minhu << ", rhou max = " << maxrhou << ", rhou min = " << minrhou << endl;
        }


        Info << "pre Tu internalField" << endl;

        forAll(SPDFTu[nf], celli)
        {
            gasMixtureProperties mixture = 0.0 * gasProperties[0];

            scalarField Yunb(Y.size(), 0.0);
            forAll(Yunb, kk)
            {
                //if(Ytracers[kk][celli] > SMALL)
                {
                    Yunb[kk] = SPDFYtracers[nf][kk][celli];
                }
            }
            //Yunb /= sum(Yunb);

            forAll(Yunb, nf)
            {
                mixture += Yunb[nf] * gasProperties[nf]; ///gasProperties[nf].W()*gasProperties[nf];
            }

    //        Tu[celli] = mixture.THa(hu[celli], p[celli], Tu[celli]);
            SPDFTu[nf][celli] = mixture.THa(hu[celli], p[celli], 1000.0);
            SPDFhu[nf][celli] = mixture.Ha(p[celli], Tu[celli]);

        }

        Info << "pre Tu correctBoundaryConditions()" << endl;

    //    Tu.correctBoundaryConditions();

        Info << "pre Tu boundaryField()" << endl;
        volScalarField::Boundary& hub = SPDFhu[nf].boundaryFieldRef();
        volScalarField::Boundary& Tub = SPDFTu[nf].boundaryFieldRef();

        forAll(hu.boundaryField(), patchi)
        {
            const fvPatchScalarField& pTu = SPDFTu[nf].boundaryField()[patchi];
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
                            Yunb[kk] = SPDFYtracers[nf][kk].boundaryField()[patchi][facei];
                        }
                    }
                    Yunb /= sum(Yunb);

                    forAll(Ytracers, nf)
                    {
                        mixture += Yunb[nf] * gasProperties[nf]; /// gasProperties[nf].W() * gasProperties[nf];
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
                        if( SPDFYtracers[nf][kk].boundaryField()[patchi][facei] > SMALL)
                        {
                            Yunb[kk] = SPDFYtracers[nf][kk].boundaryField()[patchi][facei];
                        }
                    }
                    Yunb /= sum(Yunb);

                    forAll(Ytracers, nf)
                    {
                        mixture += Yunb[nf] * gasProperties[nf]; /// gasProperties[nf].W() * gasProperties[nf];
                    }

                    Tub[patchi][facei] = mixture.THa(hub[patchi][facei], pP[facei], 1000.0);

                }
            }
        }

        Info << "post Tu boundaryField()" << endl;

        hui.correctBoundaryConditions();

    //    Pout << "Processor, max TU = " << max(Tu.internalField()) << ", min TU = " << min(Tu.internalField()) << endl;
    //    Pout << "Processor, max TU fromh = " << max(Tufromh) << ", min Tfromh = " << min(Tufromh) << endl;

        //Pout << "rhou internal PRE" << endl;

        forAll(rhoui, celli)
        {
            gasMixtureProperties mixture = 0.0 * gasProperties[0];

            forAll(Ytracers, nf)
            {
                mixture += Ytracers[nf][celli] *gasProperties[nf]; ///gasProperties[nf].W()*gasProperties[nf];
            }

            SPDFrhou[nf][celli] = mixture.rho(p[celli], Tu[celli]);
            SPDFCpu[nf][celli] = mixture.Cp(p[celli], Tu[celli]);
        }

        //Pout << "rhou internal POST" << endl;

        volScalarField::Boundary& Cpub = SPDFCpu[nf].boundaryFieldRef();

        //Pout << "rhou bf PRE" << endl;

        forAll(rhoui.boundaryField(), patchi)
        {

            forAll(rhoui.boundaryField()[patchi], facei)
            {

                gasMixtureProperties mixture = 0.0 * gasProperties[0];


                forAll(Ytracers, nf)
                {
                    mixture += Ytracers[nf].boundaryField()[patchi][facei] * gasProperties[nf];///gasProperties[nf].W()*gasProperties[nf];
                }

                rhoub[patchi][facei] = mixture.rho(p.boundaryField()[patchi][facei], SPDFTu[nf].boundaryField()[patchi][facei]);

                Cpub[patchi][facei] = mixture.Cp(p.boundaryField()[patchi][facei], SPDFTu[nf].boundaryField()[patchi][facei]);
            }

        }

        rhou.correctBoundaryConditions();

        //Pout << "rhou bf POST" << endl;

        forAll(tuCut, celli)
        {
            #ifdef _dualFuelDualTable
            tuCut[celli] = max(SPDFTu[nf][celli], flamelets.tMinForLibrary());
            #else
            tuCut[celli] = max(SPDFTu[nf][celli], flamelets->tMinForLibrary());
            #endif
        }

        minrhou = min(rhoui.internalField()).value();
        maxrhou = max(rhoui.internalField()).value();
        minhu = min(hui.internalField()).value();
        maxhu = max(hui.internalField()).value();
        reduce(maxhu, maxOp<scalar>());
        reduce(maxrhou, maxOp<scalar>());
        reduce(minhu, minOp<scalar>());
        reduce(minrhou, minOp<scalar>());

    }

    {
        #include "computeTTu.H"
    }

    */
    }

}

solverPerformance::debug = tmpSolverPerfDebug;