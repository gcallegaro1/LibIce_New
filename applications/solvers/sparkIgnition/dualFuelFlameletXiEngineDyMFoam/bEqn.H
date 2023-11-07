const dimensionedScalar smallSu("smallSu", dimLength/dimTime, SMALL);
const dimensionedScalar smallFT("smallFT", dimensionSet(0, 1, 0, 0, 0, 0, 0), SMALL);

//- Update EGR, ZFuelPure1, ZFuelPure2
forAll(Eqvr, celli)
{
    if(imposedActualEGR)
    {
        actualEGR[celli] = imposedEGRVal;
    }
    else
    {
        //- Calculate EGR
        if(solveEGRTransport)
        {
            actualEGR[celli] =  min(max(transpEGR()[celli], 0.0), 1.0);
        }
        else
        {
            //- Calculate YtracerFuel1TotCellI for the multi-component Fuel1
            scalar YtracerFuel1TotCellI = 0.0;

            forAll(fuel1Index, f1i)
	        {
	            label fuel1ComponentIndex = fuel1Index[f1i];
	            YtracerFuel1TotCellI += Ytracers[fuel1ComponentIndex][celli];
	        }
	        
	        //- Calculate YtracerFuel2TotCellI for the multi-component Fuel2
            scalar YtracerFuel2TotCellI = 0.0;

            forAll(fuel2Index, f2i)
	        {
	            label fuel2ComponentIndex = fuel2Index[f2i];
	            YtracerFuel2TotCellI += Ytracers[fuel2ComponentIndex][celli];
	        }
	    
	        //- Calculate the actualEGR //OLD version EGR
	        /*
            actualEGR[celli] =
                                1.0
                                -
                                    (YtracerFuel1TotCellI+YtracerFuel2TotCellI+Ytracers[o2Index][celli]*(1.0 + .766/.233))
                                    /
                                    (YtracerFuel1TotCellI+YtracerFuel2TotCellI+Ytracers[o2Index][celli]+Ytracers[n2Index][celli]+Ytracers[co2Index][celli]+Ytracers[h2oIndex][celli]);
                                    //- Maybe better to iterate over all Ytracers for denominator calculation?
            */
                                            
            actualEGR[celli] = 1.0 - (YtracerFuel1TotCellI+YtracerFuel2TotCellI+Ytracers[o2Index][celli]*(1.0 + .766/.233));
        }
    }
    
    //- Calculate global air-fuel ratio
    //actualAFRatio[celli] = 1.0 / (Z[celli] + SMALL) - 1.0;        //OLD version without EGR
    actualAFRatio[celli] = (1.0 - Z[celli] - actualEGR[celli]) / (Z[celli] + SMALL);
    
    
    // * * * *  Update ZFuelPure1 and ZFuelPure2 for tables access  * * * * //
    
    //- Calculate denominators for the correction coefficient of each fuel
    scalar coeffDENForFuel1 = 1.0 - actualEGR[celli] - ZFuel2[celli];
    scalar coeffDENForFuel2 = 1.0 - actualEGR[celli] - ZFuel1[celli];
    
    if(coeffDENForFuel1 < SMALL)
    {
        Pout << "--> WARNING! coeffDENForFuel1 = " << coeffDENForFuel1 << ", hence limited to " << SMALL << " value!" << endl;
        coeffDENForFuel1 = SMALL;
    }

    if(coeffDENForFuel2 < SMALL)
    {
        Pout << "--> WARNING! coeffDENForFuel2 = " << coeffDENForFuel2 << ", hence limited to " << SMALL << " value!" << endl;
        coeffDENForFuel2 = SMALL;
    }
    
    //- Calculate the correction coefficient of each fuel
    coeffForFuel1[celli] = (1.0 - actualEGR[celli]) / coeffDENForFuel1;
    coeffForFuel2[celli] = (1.0 - actualEGR[celli]) / coeffDENForFuel2;
    
    //- Calculate the ZFuelPure1 and ZFuelPure2
    ZFuelPure1[celli] = coeffForFuel1[celli] * ( ZFuel1[celli] / ((Z[celli] * ( 1.0 + actualAFRatio[celli]) ) + SMALL) );
    ZFuelPure2[celli] = coeffForFuel2[celli] * ( ZFuel2[celli] / ((Z[celli] * ( 1.0 + actualAFRatio[celli]) ) + SMALL) );
    
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
}

actualEGR.correctBoundaryConditions();
ZFuelPure1.correctBoundaryConditions();
ZFuelPure2.correctBoundaryConditions();

//- Update stoichiometric global air-fuel ratio from LFS table
//volScalarField stoichAFRatio(unstrainedLaminarFlameSpeed->alphaStoich());
stoichAFRatio = unstrainedLaminarFlameSpeed->alphaStoich();

Info << "stoichAFRatio max = " << max(stoichAFRatio).value() << ", min = " << min(stoichAFRatio).value() << endl;
Info << "actualAFRatio max = " << max(actualAFRatio).value() << ", min = " << min(actualAFRatio).value() << endl;
Info << "coeffForFuel1 max = " << max(coeffForFuel1).value() << ", min = " << min(coeffForFuel1).value() << endl;
Info << "coeffForFuel2 max = " << max(coeffForFuel2).value() << ", min = " << min(coeffForFuel2).value() << endl;

//- Calculate the global equivalence ratio
forAll(Eqvr, celli)
{
    //- Calculate global air-fuel ratio
    //scalar actualAFRatio = 1.0 / (Z[celli] + SMALL) - 1.0;        //OLD version without EGR
    //scalar actualAFRatio = (1.0 - Z[celli] - actualEGR[celli]) / (Z[celli] + SMALL);
    
    //- Calculate the global equivalence ratio
    Eqvr[celli] = stoichAFRatio[celli]/(actualAFRatio[celli]+SMALL);
}

Eqvr.correctBoundaryConditions();


if(solveEGRTransport)
{
    Info << "Actual EGR value imposed equal to tranported EGR" << endl;
}

Info << "Eqvr max = " << max(Eqvr).value() << ", min = " << min(Eqvr).value() << endl;
Info << "EGR max = " << max(actualEGR).value() << ", min = " << min(actualEGR).value() << endl;

dimensionedScalar SuMin = 0.01*Su.average();                        //OLD implementation (kept for dimensional reasons)
dimensionedScalar SuMax = 4*Su.average();                           //OLD implementation (kept for dimensional reasons)
SuMin.value() = 0.01*chamberVolumeAverage(Su, mesh, cylCells);      //NEW implementation (general)
SuMax.value() = 4*chamberVolumeAverage(Su, mesh, cylCells);         //NEW implementation (general)

Info << "SuMax = " << SuMax.value() << " [m/s], SuMin = " << SuMin.value() << " [m/s]" << endl;

// Calculate the unstrained laminar flame speed
// ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
volScalarField Su0(unstrainedLaminarFlameSpeed()());

if(includeMixtureFractionVarianceOnSu)
{
    Su0 = unstrainedLaminarFlameSpeed->SuFromBetaPDF(Z, Z2, flamelets.stoichiometricMixtureFraction(), alphaPDF, betaPDF);
}

volScalarField SuLimit = Su0;

forAll(SuLimit, celli)
{
    SuLimit[celli] = max(Su0[celli], 1e-5);

    if(limitSuWithKarlovitz)
    {
        if(Karlovitz[celli] > KaLimit)
        {
            SuLimit[celli] *= 0.1;
        }
    }

}

//Pout << "max SuLimit = " << max(SuLimit.internalField()) << endl;

forAll(Su.mesh().boundary(), patchi)
{
    forAll(Su.mesh().boundary()[patchi], facei)
    {
        SuLimit.boundaryFieldRef()[patchi][facei] =  max(Su0.boundaryFieldRef()[patchi][facei], 1e-5);
    }
}


//  *  *  *  Update Eta and sL0 to identify the local combustion regime (according to Gulder, 1990 paper)  *  *  *  //

//Info << "Uprime" << endl;
volScalarField up(uPrimeCoef*sqrt((2.0/3.0)*turbulence->k()));
    
lTurb = ::pow(0.09, 0.75) * pow(turbulence->k(), 1.5)/(turbulence->epsilon());
ReL = sqrt(2.0/3.0*turbulence->k()) * lTurb / (muu/rhou);
Eta = pow(pow(muu/rhou,3.0)/(turbulence->epsilon()),0.25);

deltaL0 = (muu/rhou)/SuLimit;   // consistent with Gulder
//deltaL0 = 2.0 * kappau/0.85/Cpu/rhou/SuLimit * pow(Tb/Tu, 0.7);
deltaLTherm = (kappau/Cpu/rhou)/SuLimit;

lengthRatio = Eta/deltaL0;
upOverSL = up/(SuLimit+smallSu);
ltOverDeltaL = lTurb/(deltaL0+smallFT);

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

//Pout << "Eta max = " << max(Eta).value() << ", min = " << min(Eta).value() << endl;
//Pout << "flameThickness deltaL0 max = " << max(deltaL0).value() << ", min = " << min(deltaL0).value() << endl;
//Pout << "lengthRatio max = " << max(lengthRatio).value() << ", min = " << min(lengthRatio).value() << endl;

// ~~~~~~~~~~~~~~~~~


if (ign.ignited())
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

    // Calculate turbulent flame speed flux
    // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
//    surfaceScalarField phiSt("phiSt", fvc::interpolate(rhou*SuLimit*Xi*I0)*nf); // flame stretch included in Xi computation!
    surfaceScalarField phiSt("phiSt", fvc::interpolate(rhou*Su*Xi)*nf); // flame stretch included in Xi computation!

    if(includeTurbulentStretchOnSu)
    {
        phiSt *= fvc::interpolate(I0Bray);
    }

    scalar StCoNum = max
    (
        mesh.surfaceInterpolation::deltaCoeffs()
       *mag(phiSt)/(fvc::interpolate(rho)*mesh.magSf())
    ).value()*runTime.deltaTValue();

    Info<< "Max St-Courant Number = " << StCoNum << endl;

    //#include "solvebJet.H"


    volScalarField tTurb = turbulence->k()/turbulence->epsilon();

    forAll(isPrechamber, celli)
    {
        if(isPrechamber[celli])
        {
            tTurb[celli] = GREAT;
        }
    }

    // Create b equation
    // ~~~~~~~~~~~~~~~~~
    fvScalarMatrix bEqn
    (
        fvm::ddt(rho, b)
      + mvConvection->fvmDiv(phi, b)
      + fvm::div(phiSt, b)
      - fvm::Sp(fvc::div(phiSt), b)
      - fvm::laplacian(thermo.mu() + turbulence->mut() / Sct * XiIgn, b)
      //+ fvm::Sp(rhou*cTurbJet/tTurb*(1.0 - b)*(1.0 - bJet) , b)
     ==
        fvOptions(rho, b)
    );


    // Add ignition cell contribution to b-equation
    // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    #include "igniteb.H"

    //#include "igniteJet.H"


    // Solve for b
    // ~~~~~~~~~~~
    bEqn.relax();

    fvOptions.constrain(bEqn);

    bEqn.solve();

    fvOptions.correct(b);

    b.max(0.0);
    b.correctBoundaryConditions();

    Info<< "min(b) = " << min(b).value() << endl;

    //RRSplit = rhou*Su*Xi*mag(grad(b))/(rhou*Su*Xi*mag(grad(b)) + rhou*cTurbJet/tTurb*(1.0 - b)*(1.0 - bJet)*b);
    volScalarField RRPremixed = rhou*Su*Xi*mag(fvc::grad(b));
    //volScalarField RRJet = rhou*cTurbJet/tTurb*(1.0 - b)*(1.0 - bJet)*b;
    volScalarField RRJet = rhou*cTurbJet/tTurb*(1.0 - b)*b;

    forAll(RRSplit, celli)
    {
        scalar num = RRPremixed[celli];
        scalar den = max(RRPremixed[celli] + RRJet[celli], SMALL);
        RRSplit[celli] = num/den;
    }

    RRSplit.correctBoundaryConditions();


    // Calculate coefficients for Gulder's flame speed correlation
    // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    //Info << "Uprime" << endl;

  //volScalarField up(uPrimeCoef*sqrt((2.0/3.0)*turbulence->k()));
  //volScalarField up(sqrt(mag(diag(n * n) & diag(turbulence->r()))));

    //Info << "epsilon" << endl;
    volScalarField epsilon(pow(uPrimeCoef, 3)*turbulence->epsilon());

    //Info << "tauEta" << endl;
    volScalarField tauEta(sqrt(muu/(rhou*epsilon)));

    //Info << "Reta" << endl;
    Reta =
    (
        up
      / (
            sqrt(epsilon*tauEta)
          + dimensionedScalar("1e-8", up.dimensions(), 1e-8)
        )
    );

    //Info << "phiXi" << endl;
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

    //Info << "sigmat" << endl;
    volScalarField sigmat((n & n)*fvc::div(Ut) - (n & fvc::grad(Ut) & n));

    //Info << "sigmas" << endl;
    volScalarField sigmas
    (
        ((n & n)*fvc::div(U) - (n & fvc::grad(U) & n))/Xi
      + (
            (n & n)*fvc::div(SuLimit*n)
          - (n & fvc::grad(SuLimit*n) & n)
        )*(Xi + scalar(1))/(2*Xi)
    );

    //Info << "BEFORE: sigmat max = " << max(sigmat).value() << ", sigmat min = " << min(sigmat).value() << endl;
    //Info << "BEFORE: sigmas max = " << max(sigmas).value() << ", sigmas min = " << min(sigmas).value() << endl;

/*
    if (!LESTurbModel)
    {
        volScalarField zeroST
        (
            IOobject
            (
                "zeroST",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar("zero", sigmat.dimensions(), 0.0),
            zeroGradientFvPatchScalarField::typeName
        );

        volScalarField zeroSS
        (
            IOobject
            (
                "zeroSS",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar("zero", sigmas.dimensions(), 0.0),
            zeroGradientFvPatchScalarField::typeName
        );

        sigmat = zeroST;
        sigmas = zeroSS;
    }

    Info << "sigmat max = " << max(sigmat).value() << ", sigmat min = " << min(sigmat).value() << endl;
    Info << "sigmas max = " << max(sigmas).value() << ", sigmas min = " << min(sigmas).value() << endl;
*/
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

        // *  *  *  Compute averaged features on surrounding fresh mixture  *  *  * //

#       include "computeAverageFreshMixture.H"

        // *  *  *  Compute the algebraic laminar-turbulent flame transition  *  *  * //

#       include "algebraicLamTurbTrans.H"

        // *  *  *  Compute the equivalent 1D flame kernel evolution  *  *  * //

        scalar flameThickness = (muuForIgnition[0]/rhouForIgnition[0])/SuForIgnition[0];    // consistent with Gulder

        Info << "flameThickness  = " << flameThickness << endl;

        Info << "rhouForIgnition[0]/rhobForIgnition[0]  = " << rhouForIgnition[0]/rhobForIgnition[0] << endl;
        Info << "stretch.value()  = " << stretch.value() << endl;
        Info << "::pow(stretch.value(),0.5)  = " << ::pow(stretch.value(),0.5) << endl;

#       include "checkFlameRegime.H"
        //scalar averagePressure = p.weightedAverage(mesh.V()).value();     //OLD implementation
        scalar averagePressure = chamberVolumeAverage(p, mesh, cylCells);   //NEW implementation (general)

#       include "compute1DFlameKernel.H"
        Info << "Computed flame kernel" << endl;

        // *  *  *  Compute activation temperature and Lewis number  *  *  * //

/*
        if (LewisNumbModel)
        {
            #include "computeTact.H"
            #include "computeLewisNumber.H"
        }
*/
        // *  *  *  Update flame stretch and include its effect in Xi  *  *  * //

        Info << "Computing Stretch" << endl;
#       include "stretchModel.H"
        Info << "max I0 = " << max(I0).value() << ", min I0 = " << min(I0).value() << endl;

        Info << "Computed Stretch" << endl;
        volScalarField XiStar(XiEqStar);

        forAll(mesh.C(), celli)
        {
            if(BrayStretchOnXi) //Modify I0Bray in order to be chosen as an alternative with respect to other stretch models (maybe dedicated class?)
            {
                XiStar[celli] = I0Bray[celli] + wrinklingFactor*::pow(I0Bray[celli],0.5)*(XiEqStar[celli] - 1.0);
            }
            else
            {
                XiStar[celli] = stretch.value() + wrinklingFactor*::pow(stretch.value(),0.5)*(XiEqStar[celli] - 1.0);
            }
        }

        Info << "XiEqStar max = " << max(XiEqStar).value() << ", XiEqStar min = " << min(XiEqStar).value() << endl;
        Info << "XiStar max = " << max(XiStar).value() << ", XiStar min = " << min(XiStar).value() << endl;

        // *  *  *  Compute Xi with stretch effect and algebraic laminar-turbulent transition  *  *  * //

        Info << "pre solve" << endl;

        Xi = scalar(1.001)
          + (
                scalar(1)
              + (2*XiShapeCoef)
               *(scalar(0.5) - min(max(b, scalar(0)), scalar(1)))
            )*(XiStar - scalar(1.001));

        Xi.correctBoundaryConditions();


        Info << "post solve" << endl;

        Info << "Xi max = " << max(Xi).value() << ", Xi min = " << min(Xi).value() << endl;

        Info << "XiIgnition = " <<  XiIgnition.value() << endl;
        XiIgnition.value() = wrinklingFactor;

    }
    else if (XiModel == "transport")
    {
        // Calculate Xi transport coefficients
        // and DNS data for the rate of generation
        // with a linear correction function to give a plausible profile for Xi
        // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

        //NEW IMPLEMENTATION

        // *  *  *  Compute averaged features on surrounding fresh mixture  *  *  * //

        Info << "XiTr 1" << endl;
#       include "computeAverageFreshMixture.H"

        // *  *  *  Compute the algebraic laminar-turbulent flame transition  *  *  * //

        Info << "XiTr 2" << endl;
#       include "algebraicLamTurbTrans.H"

        // *  *  *  Compute the equivalent 1D flame kernel evolution  *  *  * //

        scalar flameThickness = (muuForIgnition[0]/rhouForIgnition[0])/SuForIgnition[0];    // consistent with Gulder
//        scalar flameThickness = 2.0 * kappauForIgnition[0]/0.85/CpuForIgnition[0]/rhouForIgnition[0]/SuForIgnition[0] * ::pow(TbForIgnition[0]/TuForIgnition[0], 0.7);

        Info << "flameThickness  = " << flameThickness << endl;

        Info << "rhouForIgnition[0]/rhobForIgnition[0]  = " << rhouForIgnition[0]/rhobForIgnition[0] << endl;
        Info << "stretch.value()  = " << stretch.value() << endl;
        Info << "::pow(stretch.value(),0.5)  = " << ::pow(stretch.value(),0.5) << endl;

#       include "checkFlameRegime.H"
        //scalar averagePressure = p.weightedAverage(mesh.V()).value();     //OLD implementation
        scalar averagePressure = chamberVolumeAverage(p, mesh, cylCells);   //NEW implementation (general)

#       include "compute1DFlameKernel.H"
        Info << "Computed flame kernel" << endl;

        // *  *  *  Compute activation temperature and Lewis number  *  *  * //

/*
        if (LewisNumbModel)
        {
            #include "computeTact.H"
            #include "computeLewisNumber.H"
        }
*/
        // *  *  *  Update flame stretch and include its effect in Xi  *  *  * //

        Info << "Computing Stretch" << endl;
#       include "stretchModel.H"
        Info << "max I0 = " << max(I0).value() << ", min I0 = " << min(I0).value() << endl;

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

        volScalarField Gstar(CtauEta*0.28/tauEta);

        volScalarField R(Gstar*XiStar/(XiStar - scalar(1)));
        Info << "R max = " << max(R).value() << ", R min = " << min(R).value() << endl;

        volScalarField G(R*(XiEq - scalar(1.001))/XiEq);
        Info << "G max = " << max(G).value() << ", G min = " << min(G).value() << endl;


        // Solve for the flame wrinkling
        // ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

        Info << "BEFORE: Xi max = " << max(Xi).value() << ", Xi min = " << min(Xi).value() << endl;

        scalar minb = min(b).value();

        scalar burntVolume = 0;
        scalar fullyBurntVolume = 0;

        forAll(rho, celli)
        {
            burntVolume += rho[celli] * (1.0 - b[celli]) *  mesh.V()[celli] / rhob[celli];
            if(b[celli] < 0.01)
            {
                fullyBurntVolume += rho[celli] * (1.0 - b[celli]) *  mesh.V()[celli] / rhob[celli];
            }
        }

        reduce(burntVolume, sumOp<scalar>());
        reduce(fullyBurntVolume, sumOp<scalar>());

        Info << "checking for Xi transport equation solution: wf = " << wrinklingFactor
        << ", minb = " << minb
        << ", fullyBurntVolume = " << fullyBurntVolume
        << ", lintVolume = " << clint*constant::mathematical::pi*::pow(lTurbForIgnition[0],3.0)/6.0 << endl;

        if
        (
            wrinklingFactor > cTrans
            &&
            minb < 1e-3
            //&&
            //fullyBurntVolume > clint*constant::mathematical::pi*::pow(lTurbForIgnition[0],3.0)/6.0
        )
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
/*
              - fvm::Sp
                (
                    rho*max
                    (
                        sigmat - sigmas,
                        dimensionedScalar("0", sigmat.dimensions(), 0)
                    ),
                    Xi
                )
*/                
              + fvOptions(rho, Xi)
            );

            //Info << "Pre ignite Xi" << endl;
            //#include "igniteXi.H"
            //Info << "Post ignite Xi" << endl;
            #include "imposeXi.H"

            XiEqn.relax();

            fvOptions.constrain(XiEqn);

            XiEqn.solve();

            fvOptions.correct(Xi);

            // Correct boundedness of Xi
            // ~~~~~~~~~~~~~~~~~~~~~~~~~
            Info << "post solve" << endl;

        }
        else
        {

            Info << "Imposing equilibrium Xi during transient, w.f. = " << wrinklingFactor
                << ", minb = " << minb << endl;

            Xi = scalar(1.001)
              + (
                    scalar(1)
                  + (2*XiShapeCoef)
                   *(scalar(0.5) - min(max(b, scalar(0)), scalar(1)))
                )*(XiStar - scalar(1.001));

            Xi.correctBoundaryConditions();

        }

        Xi.max(1.0);

        Info << "AFTER: Xi max = " << max(Xi).value() << ", Xi min = " << min(Xi).value() << endl;

    }
    else
    {
        FatalError
            << args.executable() << " : Unknown Xi model " << XiModel
            << abort(FatalError);
    }

    //scalar outputNormC = (scalar(1) - b)().weightedAverage(mesh.V()).value(); //OLD implementation
    scalar outputNormC = chamberVolumeAverage((scalar(1) - b), mesh, cylCells); //NEW implementation (general)   
    
    Info<< "Combustion progress = "
        << 100*outputNormC << "%"
        << endl;

}
