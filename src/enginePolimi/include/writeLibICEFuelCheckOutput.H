bool procToWrite
(
    !Pstream::parRun()
    ||
    (
        Pstream::parRun()
        &&
        Pstream::master()
    )
);

scalar curInjectedMass = 0; //dieselSpray.injectedMass(runTime.value());

forAll(parcels.injectors(), inji)
{
    curInjectedMass += parcels.injectors()[inji].massInjected();
}

scalar totMassCurr = fvc::domainIntegrate(rho).value();

scalar totFuelMass = fvc::domainIntegrate(rho*Z).value();

if(procToWrite)
{
    deltaMassBomb << runTime.timeName() << "\t" << totMassCurr - totMass0 << "\t"  << endl;

    totFuelBomb <<  runTime.timeName() 
                << "\t" << totFuelMass
                << "\t" << cumEvapMass
                << "\t" << curInjectedMass
                << "\t" << totFuelMass/(max(totMassCurr - totMass0, SMALL))
                << "\t" << (curInjectedMass)/(max(totMassCurr - totMass0, SMALL))
                << "\t" << (curInjectedMass)/(max(totFuelMass, SMALL))
                << endl;

}

