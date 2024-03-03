
if(dichotomicVectorsSym)
{
    #include "DichotomicVectorsSym.H"
}
else
{
    #include "DichotomicVectors.H"
}

//Info<< "Wiener 1: ExecutionTime = " << runTime.elapsedCpuTime() << " s"
//    << "  ClockTime = " << runTime.elapsedClockTime() << " s"
//    << nl << endl;

volScalarField  gamma = turbulence->nut();
volScalarField  alpha = thermophysicalTransport->alphaEff()()/rho;

//Info << "max gamma = " << max(gamma).value() << ", min gamma = " << min(gamma).value() << endl;
//Info << "max alpha = " << max(alpha).value() << ", min gamma = " << min(alpha).value() << endl;

forAll(gamma, celli)
{
    gamma[celli] = max(gamma[celli], SMALL);
    alpha[celli] = max(alpha[celli], SMALL);
}

//Info<< "Wiener 2: ExecutionTime = " << runTime.elapsedCpuTime() << " s"
//    << "  ClockTime = " << runTime.elapsedClockTime() << " s"
//    << nl << endl;

volScalarField::Boundary& gammab = gamma.boundaryFieldRef();
volScalarField::Boundary& alphab = alpha.boundaryFieldRef();

forAll(gammab, patchi)
{
    forAll(gammab[patchi], facei)
    {
        gammab[patchi][facei] = max(SMALL, gammab[patchi][facei]);
        alphab[patchi][facei] = max(SMALL, alphab[patchi][facei]);
    }
}

//Info<< "Wiener 3: ExecutionTime = " << runTime.elapsedCpuTime() << " s"
//    << "  ClockTime = " << runTime.elapsedClockTime() << " s"
//    << nl << endl;

volScalarField powGamma = pow(2.0*gamma, 0.5);
volScalarField powAlpha= pow(2.0*alpha, 0.5);

forAll(powGamma.boundaryField(), patchi)
{
    if(isA<wallFvPatch>(mesh.boundary()[patchi]))
    {
        const labelList& faceCells = mesh.boundary()[patchi].faceCells();
        
        forAll(faceCells, fci)
        {
            powGamma[faceCells[fci]] = 0.0;
            powAlpha[faceCells[fci]] = 0.0;            
        }
    }
}

//Info<< "Wiener 4: ExecutionTime = " << runTime.elapsedCpuTime() << " s"
//    << "  ClockTime = " << runTime.elapsedClockTime() << " s"
//    << nl << endl;

volScalarField WcZ
(
    IOobject
    (
        "WCZ",
        mesh.time().timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName        
);

volScalarField WcC
(
    IOobject
    (
        "WcC",
        mesh.time().timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName        
);

volScalarField WcH
(
    IOobject
    (
        "WcH",
        mesh.time().timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimEnergy/dimMass, 0.0),
    zeroGradientFvPatchScalarField::typeName        
);

volScalarField WcHu
(
    IOobject
    (
        "WcHu",
        mesh.time().timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimEnergy/dimMass, 0.0),
    zeroGradientFvPatchScalarField::typeName        
);

#ifdef _dualFuelDualTable

volScalarField WcZFuel1
(
    IOobject
    (
        "WCZ1",
        mesh.time().timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName        
);

volScalarField WcZFuel2
(
    IOobject
    (
        "WCZ2",
        mesh.time().timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName        
);

#endif

for(label nf = 0; nf < nStochasticFields; nf++)
{

    Info << "Computing Wiener process for field " << nf << endl;

    volScalarField& Tthermo =  SPDFT[nf];
    volScalarField& hi = SPDFh[nf];

    volScalarField& Zi = SPDFZ[nf];
    volScalarField& ci = SPDFc[nf];
    volScalarField& SPDFTui = SPDFTu[nf];
    volScalarField& SPDFTi = SPDFT[nf];

// step : Wiener process

    label inertIndex = -1;
    volScalarField Yt(0.0*Y[0]);

    dimensionedVector dW_sf = eta_sf[nf]*sqrt(runTime.deltaT());

//    Info<< "Wiener 5: ExecutionTime = " << runTime.elapsedCpuTime() << " s"
//        << "  ClockTime = " << runTime.elapsedClockTime() << " s"
//        << nl << endl;

    // mixture fraction
    {
        volScalarField&  Zi = SPDFZ[nf];

        //volScalarField WienerTerm = powGamma*( fvc::grad(Zi) & dW_sf);
        
        /*
        forAll(Zi, celli)
        {
            if(Zi[celli] > 1e-10)
            {
                scalar minMag = min(mag(WienerTerm[celli]), mag(Zi[celli]));
                WienerTerm[celli] = WienerTerm[celli]/(mag(WienerTerm[celli]) + SMALL) * minMag;
            }
        }
        */

        volScalarField dZi = powGamma*( fvc::grad(Zi, "grad(Wiener)") & dW_sf);
        WcZ += dZi;
        Zi += dZi;
        
        if(enforceMassConservation && (nf == (nStochasticFields -1)))
        {
            Zi -= 1.0/nStochasticFields * WcZ;
        }                
        
        Zi.min(1.0);
        Zi.max(0.0);
        
        /*
        forAll(WienerTerm,icell)
        {
            if(Zi[icell] > 1) Zi[icell] = 1;
            if(Zi[icell] < 0) Zi[icell] = 0;
        }
        */

        //Zi.correctBoundaryConditions();

    }

//    Info<< "Wiener 6: ExecutionTime = " << runTime.elapsedCpuTime() << " s"
//        << "  ClockTime = " << runTime.elapsedClockTime() << " s"
//        << nl << endl;

    #ifdef _dualFuelDualTable

    // mixture fraction fuel 1
    {
        volScalarField&  Zi = SPDFZFuel1[nf];

        //volScalarField WienerTerm = powGamma*( fvc::grad(Zi) & dW_sf);
        
        /*
        forAll(Zi, celli)
        {
            if(Zi[celli] > 1e-10)
            {
                scalar minMag = min(mag(WienerTerm[celli]), mag(Zi[celli]));
                WienerTerm[celli] = WienerTerm[celli]/(mag(WienerTerm[celli]) + SMALL) * minMag;
            }
        }
        */
        
        volScalarField dZi1 = powGamma*( fvc::grad(Zi, "grad(Wiener)") & dW_sf);
        WcZFuel1 += dZi1;
        Zi += dZi1;

        if(enforceMassConservation && (nf == (nStochasticFields -1)))
        {
            Zi -= 1.0/nStochasticFields * WcZFuel1;
        }                


        Zi.min(1.0);
        Zi.max(0.0);

        //Zi.correctBoundaryConditions();

    }

//    Info<< "Wiener 7: ExecutionTime = " << runTime.elapsedCpuTime() << " s"
//        << "  ClockTime = " << runTime.elapsedClockTime() << " s"
//        << nl << endl;

    // mixture fraction fuel 2
    {
        volScalarField&  Zi = SPDFZFuel2[nf];

        //volScalarField WienerTerm = powGamma*( fvc::grad(Zi) & dW_sf);

        /*
        forAll(Zi, celli)
        {
            if(Zi[celli] > 1e-10)
            {
                scalar minMag = min(mag(WienerTerm[celli]), mag(Zi[celli]));
                WienerTerm[celli] = WienerTerm[celli]/(mag(WienerTerm[celli]) + SMALL) * minMag;
            }
        }
        */

        volScalarField dZi2 = powGamma*( fvc::grad(Zi, "grad(Wiener)") & dW_sf);
        WcZFuel2 += dZi2;
        Zi += dZi2;

        if(enforceMassConservation && (nf == (nStochasticFields -1)))
        {
            Zi -= 1.0/nStochasticFields * WcZFuel2;
        }                

        Zi.min(1.0);
        Zi.max(0.0);

        //Zi.correctBoundaryConditions();

    }

//    Info<< "Wiener 8: ExecutionTime = " << runTime.elapsedCpuTime() << " s"
//        << "  ClockTime = " << runTime.elapsedClockTime() << " s"
//        << nl << endl;

    #endif

    // progress variable

    {
        volScalarField&  ci = SPDFc[nf];

        //volScalarField WienerTerm = powGamma*( fvc::grad(ci) & dW_sf);
        
        /*
        forAll(ci, celli)
        {
            if(ci[celli] > 1e-10)
            {
                scalar minMag = min(mag(WienerTerm[celli]), mag(ci[celli]));
                WienerTerm[celli] = WienerTerm[celli]/(mag(WienerTerm[celli]) + SMALL) * minMag;
            }
        }
        */
        
        volScalarField dCi = powGamma*( fvc::grad(ci, "grad(Wiener)") & dW_sf);
        WcC += dCi;
        ci += dCi;
        
        if(enforceMassConservation && (nf == (nStochasticFields -1)))
        {
            ci -= 1.0/nStochasticFields * WcC;
        }                

        //ci += powGamma*( fvc::grad(ci, "grad(Wiener)") & dW_sf);

        //ci.correctBoundaryConditions();

    }

//    Info<< "Wiener 9: ExecutionTime = " << runTime.elapsedCpuTime() << " s"
//        << "  ClockTime = " << runTime.elapsedClockTime() << " s"
//        << nl << endl;

    #include "updateSPDFComposition.H"

//    Info<< "Wiener 10: ExecutionTime = " << runTime.elapsedCpuTime() << " s"
//        << "  ClockTime = " << runTime.elapsedClockTime() << " s"
//        << nl << endl;

    // for enthalpy
    {
        volScalarField&   hSF = SPDFh[nf];

        //volScalarField WienerTerm = powAlpha*( fvc::grad(hSF) & dW_sf);
        
        /*
        forAll(hSF, celli)
        {
            {
                scalar minMag = min(mag(WienerTerm[celli]), mag(hSF[celli]));
                WienerTerm[celli] = WienerTerm[celli]/(mag(WienerTerm[celli]) + SMALL) * minMag;
            }
        }
        */

        //hSF += powAlpha*( fvc::grad(hSF, "grad(Wiener)") & dW_sf);

        volScalarField dhSf = powAlpha*( fvc::grad(hSF, "grad(Wiener)") & dW_sf);
        WcH += dhSf;
        hSF += dhSf;
        
        if(enforceMassConservation && (nf == (nStochasticFields -1)))
        {
            hSF -= 1.0/nStochasticFields * WcH;
        }                


        /*
        forAll(rho, icell)
        {
            gasHThermoPhysics mixture(0.0*gasProperties[0]);

            for(label kk = 0; kk < Y.size(); kk++)
            {
                mixture += SPDFY[nf][kk][icell]*gasProperties[kk];
            }

            hSF[icell]   = max(mixture.Ha(p[icell], 200.),hSF[icell]);
            hSF[icell]   = min(mixture.Ha(p[icell], 4999.),hSF[icell]);
        }
        */
        
        //hSF.correctBoundaryConditions();

    }

//    Info<< "Wiener 11: ExecutionTime = " << runTime.elapsedCpuTime() << " s"
//        << "  ClockTime = " << runTime.elapsedClockTime() << " s"
//        << nl << endl;


    // for unburnt enthalpy
    {
        volScalarField&   huSF = SPDFhu[nf];

        //volScalarField WienerTerm = powAlpha*( fvc::grad(huSF) & dW_sf);
        
        /*
        forAll(huSF, celli)
        {
            {
                scalar minMag = min(mag(WienerTerm[celli]), mag(huSF[celli]));
                WienerTerm[celli] = WienerTerm[celli]/(mag(WienerTerm[celli]) + SMALL) * minMag;
            }
        }
        */

        //huSF += powAlpha*( fvc::grad(huSF, "grad(Wiener)") & dW_sf);


        volScalarField dhuSf = powAlpha*( fvc::grad(huSF, "grad(Wiener)") & dW_sf);
        WcHu += dhuSf;
        huSF += dhuSf;
        
        if(enforceMassConservation && (nf == (nStochasticFields -1)))
        {
            huSF -= 1.0/nStochasticFields * WcHu;
        }                
        
        /*
        forAll(rho, icell)
        {
            gasHThermoPhysics mixture(0.0*gasProperties[0]);

            for(label kk=0; kk < Y.size(); kk++)
            {
                mixture += SPDFYtracers[nf][kk][icell]*gasProperties[kk];
            }
            huSF[icell]   = max(mixture.Ha(p[icell], 200.),huSF[icell]);
            huSF[icell]   = min(mixture.Ha(p[icell], 4999.),huSF[icell]);
        }
        */
        
        //huSF.correctBoundaryConditions();

    }

//    Info<< "Wiener 12: ExecutionTime = " << runTime.elapsedCpuTime() << " s"
//        << "  ClockTime = " << runTime.elapsedClockTime() << " s"
//        << nl << endl;

    Info << "Wiener process done for stochastic field " << nf << endl;

    {
        #include "computeTTu.H"
    }

//    Info<< "Wiener 13: ExecutionTime = " << runTime.elapsedCpuTime() << " s"
//        << "  ClockTime = " << runTime.elapsedClockTime() << " s"
//        << nl << endl;

//    Info <<"For SF: " << nf << " Wiener processes done " <<tab << eta_sf[nf] << tab << mean_eta << tab << nf <<endl;

}
