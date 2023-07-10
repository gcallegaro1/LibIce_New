Switch multiComponentFuel(false);

if(chemistryProperties.found("multiComponentFuel"))
{
    multiComponentFuel = Switch(chemistryProperties.lookup("multiComponentFuel"));
}

PtrList<volScalarField> ZFuels(0);
wordList multiComponentFuelNames(0);
labelList ZFuelIndexes(0);

label bridgeFuelIndex = -1;

forAll(Y, ns)
{
    if(Y[ns].name() == fuel1Name)
    {
        bridgeFuelIndex = ns;
    }
}

Info << "bridgeFuelIndex is " << bridgeFuelIndex << endl;

if(multiComponentFuel)
{

    Info << "Multi component fuel is ON" << endl;

    dictionary multiComponentFuelDict(chemistryProperties.subDict("multiComponentFuelProperties"));
    multiComponentFuelNames = wordList(multiComponentFuelDict.lookup("multiComponentFuelNames"));
    ZFuelIndexes.setSize(multiComponentFuelNames.size(), -1);
    ZFuels.setSize(multiComponentFuelNames.size());

    Info << "Multi component fuel names are " << multiComponentFuelNames << endl;

    forAll(multiComponentFuelNames, fi)
    {
        if(composition.contains(multiComponentFuelNames[fi]))
        {

            ZFuels.set
            (
                fi,
                new volScalarField
                (
                    IOobject
                    (
                        "ZFuel" + multiComponentFuelNames[fi],
                        runTime.timeName(),
                        mesh,
                        IOobject::READ_IF_PRESENT,
                        IOobject::AUTO_WRITE
                    ),
                    ZFuel1
                )
            );

            fields.add(ZFuels[fi]);

            forAll(Y, ns)
            {
                if(Y[ns].name() == multiComponentFuelNames[fi])
                {
                    ZFuelIndexes[fi] = ns;
                }
            }

            Info << "index for " << multiComponentFuelNames[fi] <<  " is " << ZFuelIndexes[fi] << endl;


        }
        else
        {
            FatalError
                << args.executable() << "Fuel name " << multiComponentFuelNames[fi]
                << " not found in the mechanism"
                << abort(FatalError);
        }

    }

}