volScalarField& Yfuel = composition.Y(fuelName);
volScalarField& Yo2 = composition.Y("O2");
volScalarField& Yn2 = composition.Y("N2");
//volScalarField& Yegr = composition.Y("egr");
volScalarField& Yco2 = composition.Y("CO2");
volScalarField& Yco = composition.Y("CO");
volScalarField& Yh2o = composition.Y("H2O");
volScalarField& Yh2 = composition.Y("H2");

volScalarField& Yo = composition.Y("O");
volScalarField& Yoh = composition.Y("OH");
volScalarField& Yno = composition.Y("NO");
volScalarField& Yh = composition.Y("H");


volScalarField reactFuel("reactFuel", 0.0 * Yn2);


