Switch dualFuel(false);

if(chemistryProperties.found("dualFuelCombustion"))
{

    dualFuel = Switch(chemistryProperties.lookup("dualFuelCombustion"));

    if(dualFuel)
    {

        Info << "Initializing dual fuel combustion" << endl;

        dictionary dualFuelProperties(chemistryProperties.subDict("dualFuelProperties"));

        word liquidFuel(dualFuelProperties.lookup("liquidFuel"));
        word gasFuel(dualFuelProperties.lookup("gasFuel"));

        label liquidFuelIndex = -1;
        label gasFuelIndex = -1;

        forAll(Y, ns)
        {

            if(Y[ns].name() == liquidFuel)
            {
                liquidFuelIndex = ns;
            }

            if(Y[ns].name() == gasFuel)
            {
                gasFuelIndex = ns;
            }

        }

        PtrList<volScalarField> ZDualFuel(2);

        ZDualFuel.set
        (
            0,
            new volScalarField
            (
                IOobject
                (
                    "ZGas",
                    runTime.timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                Y[gasFuelIndex]
            )
        );

        ZDualFuel.set
        (
            1,
            new volScalarField
            (
                IOobject
                (
                    "ZLiquid",
                    runTime.timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                Y[liquidFuelIndex]
            )
        );

        ZDualFuel[0].write();
        ZDualFuel[1].write();
    }
}
