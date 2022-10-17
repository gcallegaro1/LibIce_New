
    scalar totMassInjected = 0;

    forAll(parcels.injectors(), inji)
    {
        totMassInjected += parcels.injectors()[inji].massInjected();
    }
    
    scalar totalMassInSystem = returnReduce(parcels.massInSystem(), sumOp<scalar>());

    Info<< "\nNumber of parcels in system.... | "
        << parcels.nParcels() << endl
        << "Injected liquid mass........... | "
        << 1e6*totMassInjected << " mg" << endl
        << "Liquid Mass in system.......... | "
        << 1e6*totalMassInSystem << " mg" << endl
        << "SMD, Dmax...................... | "
        << parcels.Dij(3,2)*1e6 << " mu, "
        << parcels.Dmax()*1e6 << " mu"
        << endl;

    scalar evapMass =
        totMassInjected
    - totalMassInSystem;

    scalar gasMass = fvc::domainIntegrate(rho).value();
    if(twoDSpray)
    {
        gasMass *= constant::mathematical::twoPi/angleOfWedge;
    }

    scalar addedMass = gasMass - gasMass0;

    Info<< "Added gas mass................. | " << 1e6*addedMass << " mg"
        << nl << "Evaporation Continuity Error... | "
        << 1e6*(addedMass - evapMass) << " mg" << endl;


