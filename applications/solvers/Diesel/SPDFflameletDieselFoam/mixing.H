
//Info << "Computing mixing" << endl;

volScalarField tauTurb = -0.5 * CPhi * turbulence->epsilon() / turbulence->k();

volScalarField cT = tauTurb * runTime.deltaT();


for(label nf = 0; nf < nStochasticFields; nf++)
{

    Info << "Computing mixing for field " << nf << endl;

    volScalarField& Tthermo =  SPDFT[nf];
    volScalarField& SPDFTui =  SPDFTu[nf];

    label inertIndex = -1;

    volScalarField& Zi = SPDFZ[nf];

    Zi = SPDFZMean + (Zi - SPDFZMean) * exp(cT);

    Zi.max(0.0);
    //Zi.correctBoundaryConditions();


    #ifdef _dualFuelDualTable

    volScalarField& ZFuel1i = SPDFZFuel1[nf];

    ZFuel1i = SPDFZFuel1Mean + (ZFuel1i - SPDFZFuel1Mean) * exp(cT);

    ZFuel1i.max(0.0);
    //ZFuel1i.correctBoundaryConditions();

    volScalarField& ZFuel2i = SPDFZFuel2[nf];

    ZFuel2i = SPDFZFuel2Mean + (ZFuel2i - SPDFZFuel2Mean) * exp(cT);

    ZFuel2i.max(0.0);
    //ZFuel2i.correctBoundaryConditions();

    #endif

    volScalarField& ci = SPDFc[nf];

    ci = c + (ci - c) * exp(cT);

    ci.max(0.0);
//    ci.min(0.0);
    //ci.correctBoundaryConditions();

    volScalarField& hi = SPDFh[nf];

    hi = h + (hi - h) * exp(cT);
    //hi.correctBoundaryConditions();

    volScalarField& hui = SPDFhu[nf];

    hui = hu + (hui - hu) * exp(cT);
    //hui.correctBoundaryConditions();

    {
        //#include "computeTTu.H"
    }

}


