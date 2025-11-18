

forAll(Eqvr, celli)
{
    scalar actualAFRatio = 1.0 / (Z[celli] + SMALL) - 1.0;

    scalar zWeight1 = ZFuel1[celli] / (max(ZFuel1[celli] + ZFuel2[celli], SMALL));
    scalar zWeight2 = 1.0 - zWeight1;

    scalar stoichAFRatio = 1.0 / (zWeight1*flamelets->stoichiometricMixtureFraction1() + zWeight2*flamelets->stoichiometricMixtureFraction2()) - 1.0;

    Eqvr[celli] = stoichAFRatio/(actualAFRatio+SMALL);
    actualEGR[celli] =
                        1.0
                        -
                            (Z[celli]+Ytracers[o2Index][celli]*(1.0 + .766/.233))
                            /
                            (Z[celli]+Ytracers[o2Index][celli]+Ytracers[n2Index][celli]+Ytracers[co2Index][celli]+Ytracers[h2oIndex][celli]);
}

Eqvr.correctBoundaryConditions();
actualEGR.correctBoundaryConditions();

Info << "Eqvr max = " << max(Eqvr).value() << ", min = " << min(Eqvr).value() << endl;
Info << "EGR max = " << max(actualEGR).value() << ", min = " << min(actualEGR).value() << endl;

dimensionedScalar SuMin = 0.01*Su.average();
dimensionedScalar SuMax = 4*Su.average();

// Calculate the unstrained laminar flame speed
// ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
volScalarField Su0(unstrainedLaminarFlameSpeed()());

if(includeMixtureFractionVarianceOnSu)
{
    Su0 = unstrainedLaminarFlameSpeed->SuFromBetaPDF(Z, Z2, flamelets->stoichiometricMixtureFraction(), alphaPDF, betaPDF);
}

volScalarField SuLimit = Su0;

forAll(SuLimit, celli)
{
    SuLimit[celli] = max(Su0[celli], 1e-5);
}

Pout << "max SuLimit = " << max(SuLimit.internalField()) << endl;

forAll(Su.mesh().boundary(), patchi)
{
    forAll(Su.mesh().boundary()[patchi], facei)
    {
        SuLimit.boundaryFieldRef()[patchi][facei] =  max(Su0.boundaryFieldRef()[patchi][facei], 1e-5);
    }
}

//  *  *  *  Update Eta and sL0 to identify the local combustion regime (according to Gulder, 1990 paper)  *  *  *  //

lTurb = ::pow(0.09, 0.75) * pow(turbulence->k(), 1.5)/(turbulence->epsilon());
ReL = sqrt(2.0/3.0*turbulence->k()) * lTurb / (muu/rhou);
Eta = pow(pow(muu/rhou,3.0)/(turbulence->epsilon()),0.25);

deltaL0 = (muu/rhou)/SuLimit;   // consistent with Gulder
//deltaL0 = 2.0 * kappau/0.85/Cpu/rhou/SuLimit * pow(Tb/Tu, 0.7);
volScalarField deltaLTherm = (kappau/Cpu/rhou)/SuLimit;

lengthRatio = Eta/deltaL0;

forAll(lengthRatio, cellI)
{
    scalar ReLmax = 3200;

    if
    (                               //- Wrinkled regime ("flameRegime = 0")
        lengthRatio[cellI] >= 1.5
        &&
        ReL[cellI] < ReLmax
    )
    {
        flameRegime[cellI] = 0;
    }
    else if
    (                       //- Thickened-Wrinkled regime ("flameRegime = 1")
        lengthRatio[cellI] >= 0.6
        &&
        ReL[cellI] < ReLmax
    )
    {
        flameRegime[cellI] = 1;
    }
    else                            //- Possible distributed rection regime ("flameRegime = 2")
    {
        flameRegime[cellI] = 2;
    }
}

Pout << "Eta max = " << max(Eta).value() << ", min = " << min(Eta).value() << endl;
Pout << "flameThickness deltaL0 max = " << max(deltaL0).value() << ", min = " << min(deltaL0).value() << endl;
Pout << "lengthRatio max = " << max(lengthRatio).value() << ", min = " << min(lengthRatio).value() << endl;

// ~~~~~~~~~~~~~~~~~
//  *  *  *  Compute average fresh mixture  *  *  *  //     

{
    scalar XiEqStarIgnition(0);
    scalar lTurbForIgnition(0);

    labelList volumesForLt(0);

    forAll(mesh.C(), celli)
    {

        vector curCentre = mesh.C()[celli];

        //forAll(volumesForLt, vi)
        {

            vector location = ignitionCenter;
            scalar diameter = flameRadius0.value()*2.0;

            if(mag(curCentre - location) < max(cVol*diameter, flameRadius.value()))
            {
                label curSize = volumesForLt.size();
                volumesForLt.setSize(curSize+1);
                volumesForLt[curSize] = celli;
            }
        }
    }

    const volScalarField& k = turbulence->k()();
    const volScalarField& epsilon = turbulence->epsilon()();
    const volScalarField& mut = turbulence->mut()();

    scalar SuForIgnition(0);
    scalar rhouForIgnition(0);
    scalar rhobForIgnition(0);

    scalar RRForIgnition(0);
    scalar GGForIgnition(0);
    scalar XiMeanIgnition(0);
    scalar mutIgnition(0);
    scalar kForIgnition(0);
    scalar epsForIgnition(0);

    scalar TbForIgnition(0);
    scalar TuForIgnition(0);
    scalar TForIgnition(0);
    scalar muuForIgnition(0);
    scalar kappauForIgnition(0);
    scalar CpuForIgnition(0);
    scalar uprimeForIgnition(0);
    scalar tTurbForIgnition(0);

    vector UForIgnition(vector::zero);


    scalar EqvrInVolume = 0;
    scalar actualEGRInVolume = 0;

    Info << "Pre average, XiEqStar max = " << max(XiEqStar).value() << ", XiEqStar min = " << min(XiEqStar).value() << endl;

    {

        scalar massInVolume = 0;
        scalar kInVolume = 0;
        scalar epsInVolume = 0;
        scalar uprimeInVolume = 0;

        scalar SuInVolume = 0;
        scalar rhouInVolume = 0;
        scalar rhobInVolume = 0;

        scalar XiInVolume = 0;
        scalar XiEqStarInVolume = 0;
        scalar mutInVolume = 0;

        scalar TuInVolume = 0;
        scalar TbInVolume = 0;
        scalar TInVolume = 0;
        scalar muuInVolume = 0;
        scalar kuInVolume = 0;

        scalar CpuInVolume = 0;
        scalar tTurbInVolume = 0;

        scalar EqvrInVolume = 0;
        scalar actualEGRInVolume = 0;
    
        vector UInVolume = vector::zero;

        forAll(volumesForLt, j)
        {
            label curCell = volumesForLt[j];

            massInVolume += b[curCell]*rho[curCell]*mesh.V()[curCell];
            kInVolume += b[curCell]*rho[curCell]*mesh.V()[curCell]*k[curCell];
            epsInVolume += b[curCell]*rho[curCell]*mesh.V()[curCell]*epsilon[curCell];
            SuInVolume += b[curCell]*rho[curCell]*mesh.V()[curCell]*SuLimit[curCell];
            uprimeInVolume += b[curCell]*rho[curCell]*mesh.V()[curCell]*::sqrt(2.0/3.0*k[curCell]);
            tTurbInVolume += b[curCell]*rho[curCell]*mesh.V()[curCell]*k[curCell]/epsilon[curCell];

            rhouInVolume += b[curCell]*rho[curCell]*mesh.V()[curCell]*rhou[curCell];
            rhobInVolume += b[curCell]*rho[curCell]*mesh.V()[curCell]*rhob[curCell];

            XiInVolume += b[curCell]*rho[curCell]*mesh.V()[curCell]*Xi[curCell];
            XiEqStarInVolume += b[curCell]*rho[curCell]*mesh.V()[curCell]*XiEqStar[curCell];

            mutInVolume += b[curCell]*rho[curCell]*mesh.V()[curCell]*mut[curCell];

            TuInVolume += b[curCell]*rho[curCell]*mesh.V()[curCell]*Tu[curCell];
            TbInVolume += b[curCell]*rho[curCell]*mesh.V()[curCell]*Tb[curCell];
            TInVolume += b[curCell]*rho[curCell]*mesh.V()[curCell]*T[curCell];
            muuInVolume += b[curCell]*rho[curCell]*mesh.V()[curCell]*muu[curCell];
            kuInVolume += b[curCell]*rho[curCell]*mesh.V()[curCell]*kappau[curCell];
            CpuInVolume += b[curCell]*rho[curCell]*mesh.V()[curCell]*Cpu[curCell];

            EqvrInVolume += b[curCell]*rho[curCell]*mesh.V()[curCell]*Eqvr[curCell];
            actualEGRInVolume += b[curCell]*rho[curCell]*mesh.V()[curCell]*actualEGR[curCell];
            UInVolume += b[curCell]*rho[curCell]*mesh.V()[curCell]*U[curCell];

        }

        reduce(kInVolume, sumOp<scalar>());
        reduce(epsInVolume, sumOp<scalar>());
        reduce(uprimeInVolume, sumOp<scalar>());
        reduce(tTurbInVolume, sumOp<scalar>());

        reduce(massInVolume, sumOp<scalar>());
        reduce(rhouInVolume, sumOp<scalar>());
        reduce(rhobInVolume, sumOp<scalar>());
        reduce(XiInVolume, sumOp<scalar>());
        reduce(XiEqStarInVolume, sumOp<scalar>());
        reduce(mutInVolume, sumOp<scalar>());
        reduce(SuInVolume, sumOp<scalar>());


        reduce(TuInVolume, sumOp<scalar>());
        reduce(TbInVolume, sumOp<scalar>());
        reduce(TInVolume, sumOp<scalar>());
        reduce(muuInVolume, sumOp<scalar>());

        reduce(kuInVolume, sumOp<scalar>());
        reduce(CpuInVolume, sumOp<scalar>());

        reduce(EqvrInVolume, sumOp<scalar>());
        reduce(actualEGRInVolume, sumOp<scalar>());

        reduce(UInVolume, sumOp<vector>());

        kInVolume /= massInVolume;
        epsInVolume /= massInVolume;

        lTurbForIgnition = ::pow(0.09, 0.75) * ::pow(kInVolume, 1.5)/epsInVolume;
        SuForIgnition = SuInVolume / massInVolume;
        rhouForIgnition = rhouInVolume/massInVolume;
        rhobForIgnition = rhobInVolume/massInVolume;

        XiMeanIgnition = XiInVolume/massInVolume;
        XiEqStarIgnition = XiEqStarInVolume/massInVolume;

        mutIgnition = mutInVolume/massInVolume;
        kForIgnition = kInVolume;
        epsForIgnition = epsInVolume;

        TuForIgnition = TuInVolume/massInVolume;
        TbForIgnition = TbInVolume/massInVolume;
        TForIgnition = TInVolume/massInVolume;
        muuForIgnition = muuInVolume/massInVolume;
        kappauForIgnition = kuInVolume/massInVolume;
        CpuForIgnition = CpuInVolume/massInVolume;
        uprimeForIgnition = uprimeInVolume/massInVolume;
        tTurbForIgnition = tTurbInVolume/massInVolume;

        EqvrInVolume /= massInVolume;
        actualEGRInVolume /= massInVolume;

        /*
        if(includeGasFlow)
        {
            UForIgnition = UInVolume/massInVolume;
        }
        */
    }

    Info << "Average lTurbForIgnition = " << lTurbForIgnition << endl;
    Info << "Average SuForIgnition = " << SuForIgnition << endl;
    Info << "Average rhouForIgnition = " << rhouForIgnition << endl;
    Info << "Average rhobForIgnition = " << rhobForIgnition << endl;

    Info << "Average XiMeanIgnition = " << XiMeanIgnition << endl;
    Info << "Average XiEqStarIgnition = " << XiEqStarIgnition << endl;

    Info << "Average EqvrInVolume = " << EqvrInVolume << endl;
    Info << "Average actualEGRInVolume = " << actualEGRInVolume << endl;

    //Pout << "kappauForIgnition = " << kappauForIgnition[0] << endl;
    //Pout << "CpuForIgnition = " << CpuForIgnition[0] << endl;
    Pout << "Average TbForIgnition = " << TbForIgnition << endl;
    Pout << "Average TuForIgnition = " << TuForIgnition << endl;
    Pout << "Average TForIgnition = " << TForIgnition << endl;

    Pout << "Average kForIgnition = " << kForIgnition << endl;
    Pout << "Average epsForIgnition = " << epsForIgnition << endl;
    Pout << "Average uprimeForIgnition = " << uprimeForIgnition << endl;
    Pout << "Average tTurbForIgnition = " << tTurbForIgnition << endl;

    Pout << "Average UForIgnition = " << UForIgnition << endl;

    //  *  *  *  *  *  *  *  *  *  *  *  *  *  *  //  

    // compute the wrinkling transition factor

    //- Algebraic laminar-turbulent flame transition proposed by Herweg and Maly

    scalar tfd = runTime.value() - ignitionTime;

    wrinklingFactor = 0.0;

    if(tfd > SMALL)
    {

        scalar velForIgnition = ::sqrt
                                (
                                    ::sqr
                                    (
                                        uprimeForIgnition
                                    )
                                    /*
                                    +
                                    ::sqr
                                    (
                                        mag(UForIgnition[0])
                                    )
                                    ::sqr(mag(flameKernelVelocity))
                                    */
                                );

        scalar t1 =
                    ::pow
                    (
                        1.0 - ::exp
                        (
                            -flameRadius.value()/(lTurbForIgnition)
                        )
                        ,
                        0.5
                    );

        scalar t2 =
                    ::pow
                    (
                        1.0 - ::exp
                        (
                            -(velForIgnition+SuForIgnition)/(lTurbForIgnition)*tfd
                        )
                        ,
                        0.5
                    );

        wrinklingFactor = t1*t2;


        dfrdt.value() = (rhouForIgnition/rhobForIgnition)*XiMeanIgnition*SuForIgnition ;
        flameRadius += dfrdt*dimensionedScalar("dtRad", dimTime, runTime.deltaTValue());

        Info    << "wrinklingFactor is = " << wrinklingFactor << "; t1 = " << t1 << ", t2 = " << t2 << ", Xi mean = " << XiMeanIgnition << ", flameRadius = " << flameRadius.value() << endl;

    }


}


{
    // progress variable
    // ~~~~~~~~~~~~~~~~~
    volScalarField c(scalar(1) - b);

    // Calculate flame normal etc.
    // ~~~~~~~~~~~~~~~~~~~~~~~~~~~

    volVectorField n(fvc::grad(b));

    volScalarField mgb(mag(n));

    dimensionedScalar dMgb = 1.0e-3*
        (b*c*mgb)().weightedAverage(mesh.V())
       /((b*c)().weightedAverage(mesh.V()) + SMALL)
      + dimensionedScalar("ddMgb", mgb.dimensions(), SMALL);

    mgb += dMgb;

    surfaceVectorField SfHat(mesh.Sf()/mesh.magSf());
    surfaceVectorField nfVec(fvc::interpolate(n));
    nfVec += SfHat*(fvc::snGrad(b) - (SfHat & nfVec));
    nfVec /= (mag(nfVec) + dMgb);
    surfaceScalarField nf((mesh.Sf() & nfVec));
    n /= mgb;

    // Calculate coefficients for Gulder's flame speed correlation
    // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    Info << "Uprime" << endl;

    volScalarField up(uPrimeCoef*sqrt((2.0/3.0)*turbulence->k()));
    volScalarField epsilon(pow(uPrimeCoef, 3)*turbulence->epsilon());
    volScalarField tauEta(sqrt(muu/(rhou*epsilon)));

    Reta =
    (
        up
      / (
            sqrt(epsilon*tauEta)
          + dimensionedScalar("1e-8", up.dimensions(), 1e-8)
        )
    );
    // Calculate Xi according to the selected flame wrinkling model
    // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    if (XiModel == "fixed")
    {
        // Do nothing, Xi is fixed!
    }
    else if (XiModel == "algebraic")
    {
        // Simple algebraic model for Xi
        // with a linear correction function to give a plausible profile for Xi
        // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        Info << "Checking flame regime" << endl;
#       include "checkFlameRegime.H"
        Info << "Checked flame regime" << endl;
        Info << "XiEqStar max = " << max(XiEqStar).value() << ", XiEqStar min = " << min(XiEqStar).value() << endl;

        scalar averagePressure = p.weightedAverage(mesh.V()).value();


        Info << "Computed Stretch" << endl;

        Info << "Wrinking factor is: " << wrinklingFactor << endl;

        volScalarField XiStar(XiEqStar);

        forAll(mesh.C(), celli)
        {
            XiStar[celli] = stretch.value() + wrinklingFactor*::pow(stretch.value(),0.5)*(XiEqStar[celli] - 1.0);
        }


        // *  *  *  Compute Xi with stretch effect and algebraic laminar-turbulent transition  *  *  * //

        Info << "Computing Xi Star" << endl;

        Xi = scalar(1.001)
          + (
                scalar(1)
              + (2*XiShapeCoef)
               *(scalar(0.5) - min(max(b, scalar(0)), scalar(1)))
            )*(XiStar - scalar(1.001));

        Xi.correctBoundaryConditions();
        Info << "Xi max = " << max(XiStar).value() << ", Xi min = " << min(XiStar).value() << endl;

    }
    else if(XiModel == "transport")
    {
        // Calculate Xi transport coefficients
        // and DNS data for the rate of generation
        // with a linear correction function to give a plausible profile for Xi
        // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#       include "checkFlameRegime.H"

        surfaceScalarField phiSt("phiSt", fvc::interpolate(rhou*Su*Xi)*nf); // flame stretch included in Xi computation!

        Info << "Computed Stretch, value = " << stretch.value() << endl;
        volScalarField XiStar(XiEqStar);

        forAll(mesh.C(), celli)
        {
            XiStar[celli] = stretch.value() + wrinklingFactor*::pow(stretch.value(),0.5)*(XiEqStar[celli] - 1.0);
        }

        Info << "XiEqStar max = " << max(XiEqStar).value() << ", XiEqStar min = " << min(XiEqStar).value() << endl;
        Info << "XiStar max = " << max(XiStar).value() << ", XiStar min = " << min(XiStar).value() << endl;


        // *  *  *  Compute Xi with stretch effect and its transport equation  *  *  * //

        volScalarField XiEq
        (
            scalar(1.001)
          + (
                scalar(1)
              + (2*XiShapeCoef)
               *(scalar(0.5) - min(max(b, scalar(0)), scalar(1)))
            )*(XiStar - scalar(1.001))
        );

        Info << "XiEq max = " << max(XiEq).value() << ", XiEq min = " << min(XiEq).value() << endl;

        volScalarField Gstar(0.28/tauEta);

        volScalarField R(Gstar*XiStar/(XiStar - scalar(1)));
        Info << "R max = " << max(R).value() << ", R min = " << min(R).value() << endl;

        volScalarField G(R*(XiEq - scalar(1.001))/XiEq);
        Info << "G max = " << max(G).value() << ", G min = " << min(G).value() << endl;


        // Solve for the flame wrinkling
        // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

        Info << "BEFORE: Xi max = " << max(Xi).value() << ", Xi min = " << min(Xi).value() << endl;

        surfaceScalarField phiXi
        (
            phiSt
    //      - fvc::interpolate(fvc::laplacian(turbulence->alphaEff(), b)/mgb)*nf
          - fvc::interpolate(fvc::laplacian(muC, b)/mgb)*nf
          + fvc::interpolate(rho)*fvc::interpolate(SuLimit*(1.0/Xi - Xi))*nf
        );

        // Calculate mean and turbulent strain rates
        // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        Info << "Ut" << endl;
        volVectorField Ut(U + SuLimit*Xi*n);

        Info << "sigmat" << endl;
        volScalarField sigmat((n & n)*fvc::div(Ut) - (n & fvc::grad(Ut) & n));

        Info << "sigmas" << endl;
        volScalarField sigmas
        (
            ((n & n)*fvc::div(U) - (n & fvc::grad(U) & n))/Xi
          + (
                (n & n)*fvc::div(SuLimit*n)
              - (n & fvc::grad(SuLimit*n) & n)
            )*(Xi + scalar(1))/(2*Xi)
        );

        Info << "BEFORE: sigmat max = " << max(sigmat).value() << ", sigmat min = " << min(sigmat).value() << endl;
        Info << "BEFORE: sigmas max = " << max(sigmas).value() << ", sigmas min = " << min(sigmas).value() << endl;


        {

            Info << "Solving Xi transport equation" << endl;

            // CS 1998

            fvScalarMatrix XiEqn
            (
                fvm::ddt(rho, Xi)
              + fvm::div(phi + phiXi, Xi, "div(phiXi,Xi)")
              - fvm::Sp(fvc::div(phiXi), Xi)
             ==
                rho*R
              - fvm::Sp(rho*(R - G), Xi)
              - fvm::Sp
                (
                    rho*max
                    (
                        sigmat - sigmas,
                        dimensionedScalar("0", sigmat.dimensions(), 0)
                    ),
                    Xi
                )
              + fvOptions(rho, Xi)
            );

            XiEqn.relax();

            fvOptions.constrain(XiEqn);

            XiEqn.solve();

            fvOptions.correct(Xi);

            // Correct boundedness of Xi
            // ~~~~~~~~~~~~~~~~~~~~~~~~~
            Info << "post solve" << endl;

        }

    }
    else
    {
        FatalError
            << args.executable() << " : Unknown Xi model " << XiModel
            << abort(FatalError);
    }

    Info<< "Combustion progress = "
        << 100*(scalar(1) - b)().weightedAverage(mesh.V()).value() << "%"
        << endl;




}
