
volScalarField RRNOPollutant
(
    IOobject
    (
        "RRNOPollutant",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimensionSet (1,-3,-1,0,0), 0.0),
    zeroGradientFvPatchScalarField::typeName
);


volScalarField RRNO2Pollutant
(
    IOobject
    (
        "RRNO2Pollutant",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimensionSet (1,-3,-1,0,0), 0.0),
    zeroGradientFvPatchScalarField::typeName
);


volScalarField RRN2OPollutant
(
    IOobject
    (
        "RRN2OPollutant",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimensionSet (1,-3,-1,0,0), 0.0),
    zeroGradientFvPatchScalarField::typeName
);



scalar maxRRNO = -GREAT;
scalar TatMaxRRNO = 0;
scalar O2atMaxRRNO = 0;
scalar N2atMaxRRNO = 0;
scalar numFormAtMaxRRNO = 0;
scalar denFormAtMaxRRNO = 0;
scalar prodFormAtMaxRRNO = 0;
scalar ZAtMaxRRNO = 0;
scalar NOAtMaxRRNO = 0;

volScalarField cNOPollutant=YNOPollutant * rho / NOPoll.W() / 1000.0;
volScalarField cNOPollutantCFD=YNOPollutantCFD * rho / NOPoll.W() / 1000.0;

{

    {


        forAll(RRNOPollutant, celli)
        {
            RRNOPollutant[celli] = 0.0;
        }

        for(label nf = 0; nf < nFlamelets; nf++)
        {

            if
            (
                nf == 0
                ||
                (nf > 0 && activeFlamelets[nf])
            )
            {
                tmp<volScalarField> tempRRNO
                (
                    new volScalarField("tempRRNO", 0.0*RRNOPollutant)
                );

                tmp<volScalarField> tempRRNO2
                (
                    new volScalarField("tempRRNO2", 0.0*RRNO2Pollutant)
                );

                tmp<volScalarField> tempRRN2O
                (
                    new volScalarField("tempRRN2O", 0.0*RRN2OPollutant)
                );

                flamelets[nf]->NOxReactionRateParallel(Z, Z2, alphaPDF, betaPDF, tempRRNO.ref(), tempRRNO2.ref(), tempRRN2O.ref());

                Info << "pre updated RRNOPollutant" << endl;

                RRNOPollutant += If[nf]*tempRRNO;
                RRNO2Pollutant += If[nf]*tempRRNO2;
                RRN2OPollutant += If[nf]*tempRRN2O;

                Info << "post updated RRNOPollutant" << endl;
            }

        }

        label nLimitedRRNO = 0;
        label nLimitedRRNO2 = 0;
        label nLimitedRRN2O = 0;

        volScalarField oldRho = rho.oldTime();

        forAll(RRNOPollutant, celli)
        {

            if(RRNOPollutant[celli] < 0.0)
            {

                scalar maxDeltaRRNO = oldRho[celli]*YNOPollutant[celli]/runTime.deltaTValue();
                scalar magRRNO = mag(RRNOPollutant[celli]);

                if(magRRNO > maxDeltaRRNO)
                {
                    RRNOPollutant[celli] = -maxDeltaRRNO;
                    nLimitedRRNO++;
                }

            }

            if(RRNO2Pollutant[celli] < 0.0)
            {

                scalar maxDeltaRRNO = oldRho[celli]*YNO2Pollutant[celli]/runTime.deltaTValue();
                scalar magRRNO = mag(RRNO2Pollutant[celli]);

                if(magRRNO > maxDeltaRRNO)
                {
                    RRNO2Pollutant[celli] = -maxDeltaRRNO;
                    nLimitedRRNO2++;
                }
            }

            if(RRN2OPollutant[celli] < 0.0)
            {

                scalar maxDeltaRRNO = oldRho[celli]*YN2OPollutant[celli]/runTime.deltaTValue();
                scalar magRRNO = mag(RRN2OPollutant[celli]);

                if(magRRNO > maxDeltaRRNO)
                {
                    RRN2OPollutant[celli] = -maxDeltaRRNO;
                    nLimitedRRN2O++;
                }
            }

        }

    }

}

Info << "pre solve" << endl;

if(flamelets[0]->thermo().composition().contains("NO"))
{
    solve
    (
        fvm::ddt(rho, YNOPollutant)
      + fvm::div(phi, YNOPollutant)
      - fvm::laplacian(thermo.mu() + rSct * turbulence->mut(), YNOPollutant)
      ==
        RRNOPollutant,
        "Yi"
    );

    YNOPollutant.max(0.0);
    YNOPollutant.correctBoundaryConditions();
}

if(flamelets[0]->thermo().composition().contains("NO2"))
{
    solve
    (
        fvm::ddt(rho, YNO2Pollutant)
      + fvm::div(phi, YNO2Pollutant)
      - fvm::laplacian(thermo.mu() + rSct * turbulence->mut(), YNO2Pollutant)
      ==
        RRNO2Pollutant,
        "Yi"
    );

    YNO2Pollutant.max(0.0);
    YNO2Pollutant.correctBoundaryConditions();
}

if(flamelets[0]->thermo().composition().contains("N2O"))
{
    solve
    (
        fvm::ddt(rho, YN2OPollutant)
      + fvm::div(phi, YN2OPollutant)
      - fvm::laplacian(thermo.mu() + rSct * turbulence->mut(), YN2OPollutant)
      ==
        RRN2OPollutant,
        "Yi"
    );

    YN2OPollutant.max(0.0);
    YN2OPollutant.correctBoundaryConditions();
}
