cloneFlamelet.setSize(nTotalFlamelets);

for(label kk = nFlamelets; kk < nTotalFlamelets; kk++)
{
    cloneFlamelet[kk] = flamelets[curFlameletIndex]().cloning();
}

scalarField flameletMassDualFuel(nFlameletsFuel2, 0.0);
scalarField flameletWeightingFactorsDualFuel(nFlameletsFuel2, 0.0);
scalarField minFuelVapInFlameletDualFuel(nFlameletsFuel2, 0.0);

dimensionedScalar dualFuelInjectedMass(combustionProperties.lookup("dualFuelInjectedMass"));

for(label kk = 0; kk < nFlameletsFuel2; kk++)
{
    flameletWeightingFactorsDualFuel[kk] = 1.0 / scalar(nFlameletsFuel2); 
    flameletMassDualFuel[kk] = flameletWeightingFactorsDualFuel[kk] * dualFuelInjectedMass.value();
}    

clonedFlamelet.setSize(nTotalFlamelets);

for(label i = nFlamelets; i < nTotalFlamelets; i++)
{
    clonedFlamelet[i] = false;
}

