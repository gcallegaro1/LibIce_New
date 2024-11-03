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
        << runTime.timeName() << "\t"  //1 - 0 
        << totMassInjected << "\t"      //2 - 1 
        << totalMassInSystem << "\t"    //3 - 2
        << totFuel << "\t"              //4 - 3 
        << liquidActiveFuel << "\t"     //5 - 4
        << liquidInactiveFuel << "\t"   //6 - 5
        << endl;    
        
}
