
scalar stoichiometricMixtureFractionFuel2
(
   readScalar(combustionProperties.lookup("stoichiometricMixtureFractionFuel2"))
);

scalar minFuelVapFuel2
(
   readScalar(combustionProperties.lookup("minFuelVapFuel2"))
);

scalar minFuelForClonedFlameletsFuel2
(
    minFuelVapFuel2
);

if(combustionProperties.found("minFuelVapForClonedFlameletsFuel2"))
{
    minFuelForClonedFlameletsFuel2 = readScalar(combustionProperties.lookup("minFuelVapForClonedFlameletsFuel2"));
}


scalar minEvaporatedMassFuel2 = 0;

if(combustionProperties.found("minEvaporatedMassFuel2"))
{
    minEvaporatedMassFuel2 = readScalar(combustionProperties.lookup("minEvaporatedMassFuel2"));
}
