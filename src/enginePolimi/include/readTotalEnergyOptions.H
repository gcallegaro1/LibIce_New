Switch solveTotalEnergy("true");

if(thermo.found("solveTotalEnergy"))
{
    solveTotalEnergy = Switch(thermo.lookup("solveTotalEnergy"));
}
