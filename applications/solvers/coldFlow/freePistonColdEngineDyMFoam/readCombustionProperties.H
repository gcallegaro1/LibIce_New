    scalar cFuel
    (
        readScalar
        (
            combustionProperties.lookup
            (
                "cFuel"
            )
        )
    );

    scalar hFuel
    (
        readScalar
        (
            combustionProperties.lookup
            (
                "hFuel"
            )
        )
    );

    scalar oFuel = 0.0;
    
    if(combustionProperties.found("oFuel"))
    {
    
        oFuel = 
        readScalar
        (
            combustionProperties.lookup
            (
                "oFuel"
            )
        );
        
    }
    
    scalar nFuel = 0.0;
    
    if(combustionProperties.found("nFuel"))
    {
        nFuel = 
        readScalar
        (
            combustionProperties.lookup
            (
                "nFuel"
            )
        );
    }
    
    word fuelName
    (
        combustionProperties.lookup
        (
            "fuelName"
        )
    );

    Info << "cFuel = " << cFuel << endl;
    Info << "hFuel = " << hFuel << endl;
    Info << "oFuel = " << oFuel << endl;
    Info << "nFuel = " << nFuel << endl;

/*    
    scalar stoichiometricMassAirFuelRatio =
        (cFuel + hFuel/4.0) * 32.0 * (1.0 + .766/.233) // O2 + N2 in air
        /
        (cFuel*12.0 + hFuel + oFuel*16.0 + nFuel*14.0);
    
    if(oFuel == 0 && nFuel == 0)
    {
        Info << "Fuel is C" << cFuel << "H" << hFuel << endl;
        Info << "Stoichiometric air/fuel ratio is = " << stoichiometricMassAirFuelRatio << endl;
    }
    else if(oFuel == 0 && nFuel != 0)
    {
        Info << "Fuel is C" << cFuel << "H" << hFuel << "N" << nFuel << endl;
        Info << "Stoichiometric air/fuel ratio is = " << stoichiometricMassAirFuelRatio << endl;
    }
    else if(oFuel != 0 && nFuel == 0)
    {
        Info << "Fuel is C" << cFuel << "H" << hFuel << "O" << oFuel << endl;
        Info << "Stoichiometric air/fuel ratio is = " << stoichiometricMassAirFuelRatio << endl;
    }
    else
    {
        Info << "Fuel is C" << cFuel << "H" << hFuel << "O" << oFuel << "N" << nFuel << endl;
        Info << "Stoichiometric air/fuel ratio is = " << stoichiometricMassAirFuelRatio << endl;
    }
*/    



// compute the stoichiometric mass air fuel ratio

    scalar stoichiometricMassAirFuelRatio =
        (cFuel + hFuel/4.0 - oFuel/2.0) * 32.0 * (1.0 + .766/.233) // O2 + N2 in air
        /
        (cFuel*12.0 + hFuel + oFuel*16.0 + nFuel*14.0);
    
    if(oFuel == 0 && nFuel == 0)
    {
        Info << "Fuel is C" << cFuel << "H" << hFuel << endl;
        Info << "Stoichiometric air/fuel ratio is = " << stoichiometricMassAirFuelRatio << endl;
    }
    else if(oFuel == 0 && nFuel != 0)
    {
        Info << "Fuel is C" << cFuel << "H" << hFuel << "N" << nFuel << endl;
        Info << "Stoichiometric air/fuel ratio is = " << stoichiometricMassAirFuelRatio << endl;
    }
    else if(oFuel != 0 && nFuel == 0)
    {
        Info << "Fuel is C" << cFuel << "H" << hFuel << "O" << oFuel << endl;
        Info << "Stoichiometric air/fuel ratio is = " << stoichiometricMassAirFuelRatio << endl;
    }
    else
    {
        Info << "Fuel is C" << cFuel << "H" << hFuel << "O" << oFuel << "N" << nFuel << endl;
        Info << "Stoichiometric air/fuel ratio is = " << stoichiometricMassAirFuelRatio << endl;
    }
    


    scalar fuelStoich = 1.0;
    scalar o2Stoich = stoichiometricMassAirFuelRatio / (1.0 + .766/.233);

    scalar stoichMixtureFraction = 1.0/(stoichiometricMassAirFuelRatio+1);
    
    Info << "Stoichiometric mixture fraction Zst = " << stoichMixtureFraction << endl;
    
    scalar ignitionH(readScalar(combustionProperties.lookup("ignitionH")));
    bool ignitionSet = false;
    scalar deltaHIgnition = 0;
    scalar ignitionHMin = ignitionH;
    if(combustionProperties.found("deltaHIgnition"))
    {
        deltaHIgnition = readScalar(combustionProperties.lookup("deltaHIgnition"));
        ignitionHMin = readScalar(combustionProperties.lookup("ignitionHMin")); 
    }    


