#ifdef _reactingMixture

    PtrList<gasHThermoPhysics> gasProperties(Y.size());
    forAll(gasProperties, i)
    {
        gasProperties.set
        (
            i,
            new gasHThermoPhysics
            (
                dynamic_cast<const reactingMixture<gasHThermoPhysics>&>
                    (thermo).speciesData()[i]
            )
        );
    }


#else



    PtrList<gasHThermoPhysics> gasProperties(Y.size());
    forAll(gasProperties, i)
    {
        gasProperties.set
        (
            i,
            new gasHThermoPhysics
            (
                thermo.subDict(composition.Y()[i].name())
            )
        );
    }

#endif
