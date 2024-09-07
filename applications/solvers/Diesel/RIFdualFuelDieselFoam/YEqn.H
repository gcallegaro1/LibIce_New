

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

for(label nf = 0; nf < nTotalFlamelets; nf++)
{

    if
    (
        nf == 0
        ||
        (nf > 0 && activeFlamelets[nf]))
    {
        Info << "updating chemical compositions, nf = " << nf << endl;

        if(!Pstream::parRun())
        {
            if(nf < nFlamelets)
            {
                flamelets[nf]().updateChemicalComposition(ZGlobal, Z2, alphaPDF, betaPDF, Ytemp, sdr[nf]().ChiSt(), sootTemp, nsootTemp, fvTemp); // Qui si integra la beta PDF
            }
            else
            {
                flamelets[nf]().updateChemicalComposition(ZGlobal, Z2, alphaPDF, betaPDF, Ytemp, sdr[nf]().ChiSt(), sootTemp, nsootTemp, fvTemp); // Qui si integra la beta PDF
            }
        }
        else
        {
            if(nf < nFlamelets)
            {
                flamelets[nf]().updateChemicalCompositionParallel(ZGlobal, Z2, alphaPDF, betaPDF, Ytemp, sdr[nf]().ChiSt(), sootTemp, nsootTemp, fvTemp); // Qui si integra la beta PDF
            }
            else
            {
                flamelets[nf]().updateChemicalCompositionParallel(ZGlobal, Z2, alphaPDF, betaPDF, Ytemp, sdr[nf]().ChiSt(), sootTemp, nsootTemp, fvTemp); // Qui si integra la beta PDF
            }
        }
        forAll(Y, ns)
        {
            Y[ns] += If[nf] * Ytemp[ns];
        }

        sootCFD += If[nf] * sootTemp;
        nsootCFD += If[nf] * nsootTemp;
        fvCFD += If[nf] * fvTemp;

        Info << "Max Fi = " << max(Fi[nf].internalField()) << endl;
    }

}

    scalarField sumSpecies(Y[0].size(), .0);

    forAll(Y, ns)
    {
        forAll(Y[ns], celli)
        {
            sumSpecies[celli] += Y[ns][celli];
        }
    }

//    Info << "max sumSpecies = " << max(sumSpecies) << ", min sumSpecies = " << min(sumSpecies) << endl;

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
    }




