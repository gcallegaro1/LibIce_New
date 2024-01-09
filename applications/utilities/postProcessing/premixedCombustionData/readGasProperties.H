Info << "Reading the gas properties" << endl;

PtrList<gasHThermoPhysics> gasProperties(composition.Y().size());

forAll (gasProperties, i)
{
    gasProperties.set
    (
        i,
        new gasHThermoPhysics
        (
            //thermo.subDict("thermodynamicProperties").subDict(composition.Y()[i].name())
            thermo.subDict(composition.Y()[i].name())
        )
    );
}

