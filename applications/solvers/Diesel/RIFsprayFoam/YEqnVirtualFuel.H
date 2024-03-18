
forAll(Ytemp, ns)
{

    forAll(Ytemp[ns], celli)
    {
        Ytemp[ns][celli] = 0.0;
    }

    Ytemp[ns].correctBoundaryConditions();
    Y[ns] = Ytemp[ns];
}

forAll(sootCFD, celli)
{
    sootCFD[celli] = 0.0;
    nsootCFD[celli] = 0.0;
    fvCFD[celli] = 0.0;
}

sootCFD.correctBoundaryConditions();
fvCFD.correctBoundaryConditions();
nsootCFD.correctBoundaryConditions();

forAll(YtempOutput, ns)
{
    forAll(YtempOutput[ns], celli)
    {
        YtempOutput[ns][celli] = 0.0;
    }

    YtempOutput[ns].correctBoundaryConditions();
    Youtput[ns] = YtempOutput[ns];
}


for(label nf = 0; nf < nFlamelets; nf++)
{

    if
    (
        nf == 0
        ||
        (nf > 0 && activeFlamelets[nf]))
    {
        Info << "updating chemical compositions" << endl;

        if(!Pstream::parRun())
        {
            flamelets[nf]().updateChemicalCompositionVirtualFuel
            (
                Z,
                Z2,
                alphaPDF,
                betaPDF,
                Ytemp,
                YtempOutput,
                sdr[nf]().ChiSt(),
                sootTemp,
                nsootTemp,
                fvTemp,
                outputSpecies,
                #ifndef _HPDI
                fuelName,
                cFuel,
                hFuel,
                oFuel,
                nFuel,
                #else
                fuelNames[fuelInFlameletAddressing[nf]],
                cFuel[fuelInFlameletAddressing[nf]],
                hFuel[fuelInFlameletAddressing[nf]],
                oFuel[fuelInFlameletAddressing[nf]],
                nFuel[fuelInFlameletAddressing[nf]],
                #endif
                stoichiometricMixtureFraction
            );
        }
        else
        {
            flamelets[nf]().updateChemicalCompositionParallelVirtualFuel
            (
                Z,
                Z2,
                alphaPDF,
                betaPDF,
                Ytemp,
                YtempOutput,
                sdr[nf]().ChiSt(),
                sootTemp,
                nsootTemp,
                fvTemp,
                outputSpecies,
                #ifndef _HPDI
                fuelName,
                cFuel,
                hFuel,
                oFuel,
                nFuel,
                #else
                fuelNames[fuelInFlameletAddressing[nf]],
                cFuel[fuelInFlameletAddressing[nf]],
                hFuel[fuelInFlameletAddressing[nf]],
                oFuel[fuelInFlameletAddressing[nf]],
                nFuel[fuelInFlameletAddressing[nf]],
                #endif
                stoichiometricMixtureFraction
            );
        }
        forAll(Y, ns)
        {
            Y[ns] += If[nf] * Ytemp[ns];
        }

        forAll(Youtput, no)
        {
            Youtput[no] += If[nf] * YtempOutput[no];
        }

        sootCFD += If[nf] * sootTemp;
        nsootCFD += If[nf] * nsootTemp;
        Info << "Max Fi = " << max(Fi[nf]).value() << endl;
    }

}

sootCFD.correctBoundaryConditions();
nsootCFD.correctBoundaryConditions();
fvCFD.correctBoundaryConditions();

scalarField sumSpecies(Y[0].size(), .0);

forAll(Y, ns)
{
    forAll(Y[ns], celli)
    {
        sumSpecies[celli] += Y[ns][celli];
    }
}

for (label i = 0; i < Y.size(); i++)
{
    volScalarField& Yi = Y[i];
    Yi.correctBoundaryConditions();
    word namei = Yi.name();

    #ifndef _HPDI
    if(namei != fuelName)
    {
        Info    << "Specie: " << namei << ", min = " << min(Y[i].internalField()) << ", max = " << max(Y[i].internalField())  << endl;
    }
    else
    {
        Info    << "Fuel: " << namei << ", min = " << min(Y[i].internalField()) << ", max = " << max(Y[i].internalField())
                << ", Z: " << namei << ", min = " << min(Z.internalField()) << ", max = " << max(Z.internalField())  << endl;
    }
    #else

    bool foundFuel = false;

    forAll(fuelNamesInFlamelets, fnfi)
    {
        if(namei != fuelNamesInFlamelets[fnfi])
        {
            Info    << "Fuel: " << namei << ", min = " << min(Y[i].internalField()) << ", max = " << max(Y[i].internalField())
                    << ", Z: " << namei << ", min = " << min(Z.internalField()) << ", max = " << max(Z.internalField())  << endl;
        }
    }        
    
    if(!foundFuel)
    {
        Info    << "Specie: " << namei << ", min = " << min(Y[i].internalField()) << ", max = " << max(Y[i].internalField())  << endl;
    }
    #endif

/*
    if(namei != fuelName)
    {
        Info    << "Specie: " << namei << ", min = " << min(Y[i]).value() << ", max = " << max(Y[i]).value()  << endl;
    }
    else
    {
        Info    << "Fuel: " << namei << ", min = " << min(Y[i]).value() << ", max = " << max(Y[i]).value()
                    << ", Z: " << namei << ", min = " << min(Z).value() << ", max = " << max(Z).value()  << endl;
    }
*/
}

#ifdef _multiComponentSupport

if(multiComponentFuel)
{

    forAll(ZFuels, fi)
    {
        forAll(Y[ZFuelIndexes[fi]], celli)
        {
            Y[ZFuelIndexes[fi]][celli] =  ZFuels[fi][celli]/(Z[celli]+SMALL)*Y[bridgeFuelIndex][celli];
        }
        Y[ZFuelIndexes[fi]].correctBoundaryConditions();
        Info    << "Specie: " << fuelNames[fi] << ", min = " << min(Y[ZFuelIndexes[fi]]).value() << ", max = " << max(Y[ZFuelIndexes[fi]]).value()  << endl;

    }
    
    forAll(Y[bridgeFuelIndex], celli)
    {
        Y[bridgeFuelIndex][celli] = 0.0;
    }
    Y[bridgeFuelIndex].correctBoundaryConditions();

}

#endif
