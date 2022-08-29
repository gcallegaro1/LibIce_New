Info << "0" << endl;
// p = dimensionedScalar("p", dimPressure, p[ip]);
p = dimensionedScalar("p", dimPressure, p0);

label o2Index = -1;
label n2Index = -1;
label co2Index = -1;
label h2oIndex = -1;
label coIndex = -1;
label h2Index = -1;

label fuelIndex = -1;
Info << "1" << endl;
forAll(Y, i)
{
    if(Y[i].name() == fuelName)
    {
        fuelIndex = i;
    }
    if(Y[i].name() == "O2")
    {
        o2Index = i;
    }
    if(Y[i].name() == "N2")
    {
        n2Index = i;
    }
    if(Y[i].name() == "CO2")
    {
        co2Index = i;
    }
    if(Y[i].name() == "H2O")
    {
        h2oIndex = i;
    }
    if(Y[i].name() == "H2")
    {
        h2Index = i;
    }
    if(Y[i].name() == "CO")
    {
        coIndex = i;
    }
}
Info << "2" << endl;
if(o2Index == -1)
{
    FatalErrorIn("O2 not found in mechanism, please check species definition") << abort(FatalError);
}
if(n2Index == -1)
{
    FatalErrorIn("N2 not found in mechanism, please check species definition") << abort(FatalError);
}
if(co2Index == -1)
{
    FatalErrorIn("CO2 not found in mechanism, please check species definition") << abort(FatalError);
}
if(h2oIndex == -1)
{
    FatalErrorIn("H2O not found in mechanism, please check species definition") << abort(FatalError);
}
if(h2Index == -1)
{
    FatalErrorIn("H2 not found in mechanism, please check species definition") << abort(FatalError);
}
if(coIndex == -1)
{
    FatalErrorIn("CO not found in mechanism, please check species definition") << abort(FatalError);
}
if(fuelIndex == -1)
{
    FatalErrorIn("fuel not found in mechanism, please check species definition") << abort(FatalError);
}
Info << "3" << endl;
labelList virtualFuelIndexes(nVirtualSpecies);
Info << "4" << endl;
forAll(Y, i)
{
    if(Y[i].name() == fuelName)
    {
        virtualFuelIndexes[virtualIndexing::fuel] = i;
    }
    if(Y[i].name() == "CO")
    {
        virtualFuelIndexes[virtualIndexing::CO] = i;
    }
    if(Y[i].name() == "CO2")
    {
        virtualFuelIndexes[virtualIndexing::CO2] = i;
    }
    if(Y[i].name() == "H2O")
    {
        virtualFuelIndexes[virtualIndexing::H2O] = i;
    }
    if(Y[i].name() == "N2")
    {
        virtualFuelIndexes[virtualIndexing::N2] = i;
    }
    if(Y[i].name() == "O2")
    {
        virtualFuelIndexes[virtualIndexing::O2] = i;
    }
    if(Y[i].name() == "H2")
    {
        virtualFuelIndexes[virtualIndexing::H2] = i;
    }
}
Info << "5" << endl;
dictionary airComposition(tableGenDict.subDict("airComposition"));

scalar initO2 = readScalar(airComposition.lookup("O2"));
scalar initCO2 = readScalar(airComposition.lookup("CO2"));
scalar initH2O = readScalar(airComposition.lookup("H2O"));

scalar initN2 = 1.0 - initO2 - initCO2 - initH2O;
Info << "6" << endl;
forAll(Y, i)
{
    Y[i] = 0.0;
    Y[i].correctBoundaryConditions();
}

Info << "7" << endl;
Y[o2Index] = initO2;
Y[o2Index].correctBoundaryConditions();

Y[n2Index] = initN2;
Y[n2Index].correctBoundaryConditions();

Y[co2Index] = initCO2;
Y[co2Index].correctBoundaryConditions();

Y[h2oIndex] = initH2O;
Y[h2oIndex].correctBoundaryConditions();

PtrList<gasHThermoPhysics> gasProperties(Y.size());
/*forAll(gasProperties, i)
{
    gasProperties.set
    (
        i,
        new gasHThermoPhysics
        (
            dynamic_cast<const multiComponentMixture<gasHThermoPhysics>&>
                (thermo).speciesData()[i]
        )
    );
}*/
Info << "8" << endl;
forAll(gasProperties, i)
{
    gasProperties.set
    (
        i,
        new gasHThermoPhysics
        (
            dynamic_cast<const multiComponentMixture<gasHThermoPhysics>&>
                (thermo).specieThermos()[i]
        )
    );
}
Info << "9" << endl;
gasHThermoPhysics mixture = 0.0 * gasProperties[0];

forAll(Y, i)
{
    mixture += Y[i][0] * gasProperties[i];
}
Info << "10" << endl;
scalar h0 = mixture.Hs(p0, T0);

thermo.he() = dimensionedScalar("h0", dimEnergy/dimMass, h0);

thermo.he().correctBoundaryConditions();

thermo.correct();

autoPtr<progressVariable> cPtr
(
    progressVariable::New
    (
        Y, gasProperties, T, chemistryProperties
    )
);

progressVariable& pv = cPtr();

Info << "T0: " << T0 << " p0: " << p0 << " Y.size(): " << Y.size() << endl;

