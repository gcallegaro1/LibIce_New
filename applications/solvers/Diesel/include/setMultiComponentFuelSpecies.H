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


