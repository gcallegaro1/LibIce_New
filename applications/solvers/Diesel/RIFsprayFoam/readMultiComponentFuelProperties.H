Switch multiComponentFuel(false);

if(chemistryProperties.found("multiComponentFuel"))
{
    multiComponentFuel = Switch(chemistryProperties.lookup("multiComponentFuel"));
}

PtrList<volScalarField> ZFuels(0);
wordList fuelNames(0);
labelList ZFuelIndexes(0);
label bridgeFuelIndex = -1;

forAll(Y, ns)
{
    if(Y[ns].name() == fuelName)
    {
        bridgeFuelIndex = ns;
    }
}

Info << "bridgeFuelIndex is " << bridgeFuelIndex << endl;

if(multiComponentFuel)
{

    Info << "Multi component fuel is ON" << endl;

    dictionary multiComponentFuelDict(chemistryProperties.subDict("multiComponentFuelProperties"));
    fuelNames = wordList(multiComponentFuelDict.lookup("fuelNames"));
    ZFuelIndexes.setSize(fuelNames.size(), -1);
    ZFuels.setSize(fuelNames.size());

    Info << "Fuel names are " << fuelNames << endl;

    forAll(fuelNames, fi)
    {
        if(composition.contains(fuelNames[fi]))
        {

            ZFuels.set
            (
                fi,
                new volScalarField
                (
                    IOobject
                    (
                        "ZFuel" + fuelNames[fi],
                        runTime.timeName(),
                        mesh,
                        IOobject::READ_IF_PRESENT,
                        IOobject::AUTO_WRITE
                    ),
                    Z
                )
            );

            fields.add(ZFuels[fi]);

            forAll(Y, ns)
            {
                if(Y[ns].name() == fuelNames[fi])
                {
                    ZFuelIndexes[fi] = ns;
                }
            }

            Info << "index for " << fuelNames[fi] <<  " is " << ZFuelIndexes[fi] << endl;


        }
        else
        {
            FatalError
                << args.executable() << "Fuel name " << fuelNames[fi]
                << " not found in the mechanism"
                << abort(FatalError);
        }

    }

}