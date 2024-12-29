

    scalar dt = runTime.deltaTValue();

    volScalarField maxZ2 = Z * (1. - Z);

    forAll(maxZ2, celli)
    {
        maxZ2[celli] = max(maxZ2[celli], VSMALL);
    }

    Info << "max Z2" << endl;

    volScalarField maxC2 = normalizedC * (1. - normalizedC);

    forAll(maxC2, celli)
    {
        maxC2[celli] = max(maxC2[celli], VSMALL);
    }
    volScalarField::Boundary& maxC2Boundary = maxC2.boundaryFieldRef();
    volScalarField::Boundary& maxZ2Boundary = maxZ2.boundaryFieldRef();

    forAll(maxC2Boundary, patchi)
    {
        forAll(maxC2Boundary[patchi], facei)
        {
            maxC2Boundary[patchi][facei] = max(maxC2.boundaryField()[patchi][facei], VSMALL);
            maxZ2Boundary[patchi][facei] = max(maxZ2.boundaryField()[patchi][facei], VSMALL);
        }
    }

    segZ2 = Z2 / (maxZ2+SMALL);

    //segC2 = c2 / (maxC2+VSMALL);

    forAll(segZ2, celli)
    {
        segZ2[celli] = max(0.0, min(segZ2[celli], 1.0));
        segC2[celli] = max(0.0, min(segC2[celli], 1.0));
    }

    volScalarField::Boundary& segZ2Boundary = segZ2.boundaryFieldRef();
    volScalarField::Boundary& segC2Boundary = segC2.boundaryFieldRef();

    forAll(segZ2.boundaryField(), patchi)
    {
        forAll(segZ2.boundaryField()[patchi], facei)
        {
            if(Z.boundaryField()[patchi][facei] < 1e-2)
            {
                segZ2Boundary[patchi][facei] = 0.0;
            }
            if(c.boundaryField()[patchi][facei] < 1e-2)
            {
                segC2Boundary[patchi][facei] = 0.0;
            }
        }
    }

    ChiC = Cchi*turbulence->epsilon()/turbulence->k()*c2;

    if(solveForC2)
    {
        fvScalarMatrix c2Eqn
        (
            fvm::ddt(rho, c2)
          + mvConvection->fvmDiv(phi, c2)
          - fvm::laplacian(thermo.mu() + rScZ2 * turbulence->mut(), c2)
          ==
            //pv2S
            2.0 * turbulence->muEff() * rScZ2 *sqr(mag(fvc::grad(normalizedC)))
          - fvm::Sp(Cchi*rho*turbulence->epsilon()/turbulence->k(), c2)
        );
        c2Eqn.solve("Yi");
    }



    if(whatToTabulate=="species")
    {
        scalarField sprayEvapOnC = parcels.Srho(0);
        for(label kk = 0; kk < pvSpeciesIndexes.size(); kk++)
        {

            label curSpeciesIndex = pvSpeciesIndexes[kk];

            if(curSpeciesIndex > -1)
            {
                sprayEvapOnC += pvCoeffs[kk]*parcels.Srho(curSpeciesIndex) ;
            }
        }

        fvScalarMatrix cEqn
        (
            fvm::ddt(rho, c)
          + mvConvection->fvmDiv(phi, c)
          - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), c)
            ==
            pvS
            //+
//            sprayEvapOnC
            //fvm::Sp(Sevap,c)
     //     ,
//            mesh.solver("Yi")
        //    mesh.solver("c")
        );
        cEqn.solve("Yi");
    
        /*
        fvScalarMatrix cForRREqn
        (
            fvm::ddt(rho, cForRR)
          + mvConvection->fvmDiv(phi, cForRR)
          - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), cForRR)
          ==
            pvS
            //+
            //sprayEvapOnC
            //fvm::Sp(Sevap, c)
            //Sevap*c
    //      ,
//            mesh.solver("Yi")
       //     mesh.solver("c")
        );
        cForRREqn.solve("c");
        */
        
    }
    else if(whatToTabulate=="sensibleEnthalpy")
    {
        //volScalarField sprayEvapOnC = 0.0 * dieselSpray.evaporationSource(0);
        scalarField sprayEvapOnC = parcels.Srho(0);
        scalarField sprayHTR = parcels.Sh();

        volScalarField muC = turbulence->mut();
        volScalarField alphaEff = thermophysicalTransport->alphaEff();

        forAll(muC, celli)
        {
            muC[celli] = alphaEff[celli];
            sprayEvapOnC[celli] = sprayHTR[celli];
        }

        fvScalarMatrix cEqn
        (
            fvm::ddt(rho, c)
          + mvConvection->fvmDiv(phi, c)
          - fvm::laplacian(muC, c)
            ==
            pvS
        );
        cEqn.solve("Yi");
        
        /*
        fvScalarMatrix cForRREqn
        (
            fvm::ddt(rho, cForRR)
          + mvConvection->fvmDiv(phi, cForRR)
          - fvm::laplacian(muC, cForRR)
            ==
            pvS
            //+
            //sprayEvapOnC
            //fvm::Sp(Sevap, c)
            //Sevap*c
         // ,
//            mesh.solver("Yi")
         //   mesh.solver("c")
        );

        cForRREqn.solve("c");
        */
    }
    else if(whatToTabulate=="h298")
    {

        tmp<volScalarField> tmuC(new volScalarField("muC", turbulence->mut()));

        volScalarField& muC = tmuC.ref();

        //volScalarField alphaEff = thermophysicalTransport->alphaEff();


        Info << "pvs max = " << max(pvS).value() << endl;

        muC = thermo.mu()+rScc * turbulence->mut();

        Info << "pre cEqn, max = " << max(c).value() << ", min = " << min(c).value() << endl;

        fvScalarMatrix cEqn
        (
            fvm::ddt(rho, c)
          + mvConvection->fvmDiv(phi, c)
          - fvm::laplacian(muC, c)
          ==
            pvS
        );
        cEqn.solve("Yi");
        Info << "post cEqn, max = " << max(c).value() << ", min = " << min(c).value() << endl;
        
        /*
        fvScalarMatrix cForRREqn
        (
            fvm::ddt(rho, cForRR)
          + mvConvection->fvmDiv(phi, cForRR)
          - fvm::laplacian(muC, cForRR)
          ==
            pvS
        );
        cForRREqn.solve("c");
        */
    }


    Info << "max c = " << max(c).value() << ", max c0 = " << max(c0).value() << ", max cMax = " << max(cMax).value()
        << ", min c = " << min(c).value() << ", min c0 = " << min(c0).value() << ", min cMax = " << min(cMax).value() << endl;


    Info << "max C = " << max(c).value() << endl;
    Info << "min C = " << min(c).value() << endl;

    Info << "max C norm = " << max(normalizedC).value() << endl;
    Info << "min C norm = " << min(normalizedC).value() << endl;
