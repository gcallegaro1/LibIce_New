Switch solveTotalEnergy("true");

if(thermo.found("solveTotalEnergy"))
{
    solveTotalEnergy = Switch(thermo.lookup("solveTotalEnergy"));
    if(!solveTotalEnergy)
    {
        Info << "Energy equation will be solved without kinetic energy" << endl;
    }
}


