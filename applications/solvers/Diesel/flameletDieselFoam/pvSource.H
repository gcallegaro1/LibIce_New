
        const volScalarField& pvForPVS = const_cast<volScalarField&>
        (mesh.lookupObject<volScalarField>(fieldNameForPvSource));

        const volScalarField& TuForPVS = const_cast<volScalarField&>
        (mesh.lookupObject<volScalarField>(TempNameForPvSource));

        pvS = (computePVS || totFuel < minFuelVap) ?
            flamelets->pvSource
            (
                runTime.deltaTValue(),
                Z,
                cZ2ForC*segZ2,
                pvForPVS,
                segC2,
                ChiSt,
                TuForPVS,
//                Tu,
                p,
                rho,
                Y,
                h,
                ShSource
            )
            :
            pvS*0.0;

        Info << "Max PVS = " << max(pvS).value() << endl;
        Info << "Min PVS = " << min(pvS).value() << endl;