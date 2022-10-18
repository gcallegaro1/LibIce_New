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
        << runTime.timeName() << "\t"  //1
        << totMassInjected << "\t"      //2
        << totalMassInSystem << "\t"    //3
        << totFuel << "\t"              //4
        << liquidActiveFuel << "\t"     //5
        << liquidInactiveFuel << "\t"   //6
        << endl;    
        
}
