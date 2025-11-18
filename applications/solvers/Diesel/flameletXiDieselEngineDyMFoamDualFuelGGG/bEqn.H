{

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

    volScalarField ZFuelRatio = ZFuel1/(Z);

    Info << "ZfuelRatio max = " << max(ZFuelRatio).value() << ", min = " << min(ZFuelRatio).value()  << endl;    
    
    //surfaceScalarField phiSt("phiSt", fvc::interpolate((1.0 - ZFuelRatio)*rhou*Su*Xi)*nf); // flame stretch included in Xi computation!
    surfaceScalarField phiSt("phiSt", fvc::interpolate(rhou*Su*Xi)*nf); // flame stretch included in Xi computation!

    scalar StCoNum = max
    (
        mesh.surfaceInterpolation::deltaCoeffs()
       *mag(phiSt)/(fvc::interpolate(rho)*mesh.magSf())
    ).value()*runTime.deltaTValue();

    Info<< "Max St-Courant Number = " << StCoNum << endl;

    fvScalarMatrix bEqn
    (
        fvm::ddt(rho, b)
      + mvConvection->fvmDiv(phi, b)
      + fvm::div(phiSt, b)
      - fvm::Sp(fvc::div(phiSt), b)
      - fvm::laplacian(thermo.mu() + turbulence->mut() / Sct * XiIgn, b)
     ==
        fvOptions(rho, b)
//      - pvS/(cMax - c0) * ZFuelRatio
//       + fvOptions(rho, b)
    );

    #include "igniteb.H"

    // Solve for b
    // ~~~~~~~~~~~
    bEqn.relax();

    fvOptions.constrain(bEqn);

    bEqn.solve();

    fvOptions.correct(b);

    Info<< "min(b) = " << min(b).value() << endl;

    // Calculate Xi flux
    // ~~~~~~~~~~~~~~~~~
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

    // Calculate the laminar flame speed in equilibrium with the applied strain
    // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    volScalarField SuInf(Su0*max(scalar(1) - sigmas/sigmaExt, scalar(0.01)));

    if (SuModel == "unstrained")
    {
        Su == Su0;
    }
    else if (SuModel == "equilibrium")
    {
        Su == SuInf;
    }
    else if (SuModel == "transport")
    {
        // Solve for the strained laminar flame speed
        // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

        Info << "Rc" << endl;

        volScalarField Rc
        (
            (sigmas*SuInf*(Su0 - SuInf) + sqr(SuMin)*sigmaExt)
            /(sqr(Su0 - SuInf) + sqr(SuMin))
        );

        Info << "max Su = " << max(Su).value() << ", min Su = " << min(Su).value() << endl;
        Info << "max Su = " << max(Su).value() << ", min Su = " << min(Su).value() << endl;

        Info << "SuEqn" << endl;

        fvScalarMatrix SuEqn
        (
            fvm::ddt(rho, Su)
          + fvm::div(phi + phiXi, Su, "div(phiXi,Su)")
          - fvm::Sp(fvc::div(phiXi), Su)
          ==
          - fvm::SuSp(-rho*Rc*Su0/Su, Su)
          - fvm::SuSp(rho*(sigmas + Rc), Su)
          + fvOptions(rho, Su)
        );

        SuEqn.relax();

        fvOptions.constrain(SuEqn);

        SuEqn.solve();

        fvOptions.correct(Su);

        // Limit the maximum Su
        // ~~~~~~~~~~~~~~~~~~~~
        Su.min(SuMax);
        Su.max(SuMin);
    }
    else
    {
        FatalError
            << args.executable() << " : Unknown Su model " << SuModel
            << abort(FatalError);
    }

}


{

    normalizedC = 1.0 - b;

    normalizedC.correctBoundaryConditions();

    Info << "Computing cMax" << endl;
    cMax = flamelets->cMax
    (
        runTime.deltaTValue(),
        Z,
        segZ2,
        normalizedC,
        segC2,
        Chi,
        tuCut,
        pCut,
        ShSource
    );

    Info << "Computing c0" << endl;
    c0 = flamelets->c0
    (
        runTime.deltaTValue(),
        Z,
        segZ2,
        normalizedC,
        segC2,
        Chi,
        tuCut,
        p,
        ShSource
    );

    c = normalizedC * (cMax - c0);
    c.correctBoundaryConditions();

}
