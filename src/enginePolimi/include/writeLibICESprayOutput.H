{


    scalar totMassInjected = 0;

    forAll(parcels.injectors(), inji)
    {
        totMassInjected += parcels.injectors()[inji].massInjected();
    }
    
    scalar totalMassInSystem = returnReduce(parcels.massInSystem(), sumOp<scalar>());
    
    scalar totFuel = fvc::domainIntegrate(rho*Z).value();
    
    scalar liquidActiveFuel = returnReduce(parcels.activeMassInSystem(), sumOp<scalar>());
    scalar liquidInactiveFuel = returnReduce(parcels.inactiveMassInSystem(), sumOp<scalar>());
    
    fuelSummaryOut 
        << runTime.timeName() << "\t" 
        << totMassInjected << "\t" 
        << totalMassInSystem << "\t" 
        << totFuel << "\t" 
        << liquidActiveFuel << "\t" 
        << liquidInactiveFuel << "\t" 
        << endl;    
        
}
