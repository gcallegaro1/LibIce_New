#ifdef _reactingMixture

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
