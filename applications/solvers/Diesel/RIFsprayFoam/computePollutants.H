PtrList<volScalarField> RRPollutants(pollutantSpecies.size());

forAll(RRPollutants, ns)
{
    RRPollutants.set
    (
        ns,
        new volScalarField
        (
            IOobject
            (
                "RRi"+pollutantSpecies[ns],
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar("zero", dimensionSet (1,-3,-1,0,0), 0.0),
            zeroGradientFvPatchScalarField::typeName
        )
    );
}

{
    forAll(RRPollutants, ns)
    {
        forAll(RRPollutants[ns], celli)
        {
            RRPollutants[ns][celli] = 0.0;
        }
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

            PtrList<volScalarField> tempRRPollutants(pollutantSpecies.size());

            forAll(tempRRPollutants, ns)
            {
                tempRRPollutants.set
                (
                    ns,
                    new volScalarField
                    (
                        IOobject
                        (
                            "tempRRi"+pollutantSpecies[ns],
                            runTime.timeName(),
                            mesh,
                            IOobject::NO_READ,
                            IOobject::NO_WRITE
                        ),
                        mesh,
                        dimensionedScalar("zero", dimensionSet (1,-3,-1,0,0), 0.0),
                        zeroGradientFvPatchScalarField::typeName
                    )
                );
            }

            flamelets[nf]->updateRRSpeciesParallel(Z, Z2, alphaPDF, betaPDF, tempRRPollutants);

            Info << "pre updated RRPollutants" << endl;

            forAll(RRPollutants, ns)
            {
                RRPollutants[ns] += If[nf]*tempRRPollutants[ns];
            }

            Info << "post updated RRPollutants" << endl;
        }

    }

}

forAll(YPollutants, ns)
{

    volScalarField& Ypi = YPollutants[ns];

    solve
    (
        fvm::ddt(rho, Ypi)
      + fvm::div(phi, Ypi)
      - fvm::laplacian(thermo.mu() + rSct * turbulence->mut(), Ypi)
      ==
        RRPollutants[ns],
        "Yi"
    );

    Ypi.max(0.0);
    Ypi.correctBoundaryConditions();

}


