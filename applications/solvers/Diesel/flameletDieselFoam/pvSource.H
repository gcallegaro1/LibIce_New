
        const volScalarField& pvForPVS = const_cast<volScalarField&>
        (mesh.lookupObject<volScalarField>(fieldNameForPvSource));

        const volScalarField& TuForPVS = const_cast<volScalarField&>
        (mesh.lookupObject<volScalarField>(TempNameForPvSource));

        //Pout << "pvs pre, max Z = " << max(Z.internalField()) << ", min Z = " << min(Z.internalField()) << endl;

        volScalarField pvS
        (
            (computePVS || totFuel < minFuelVap)?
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
            )()
            :
            volScalarField
            (
                IOobject
                (       
                    "pvNone",
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar("zero",dimDensity/dimTime, 0.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );


        /*
        forAll(mesh.boundary(), patchi)
        {
            if(isA<wallFvPatch>(mesh.boundary()[patchi]) )
            {
                const labelList& faceCells = mesh.boundary()[patchi].faceCells();
                forAll(faceCells, facei)
                {
                    label celli = faceCells[facei];
                    pvS[celli] = 0.0;
                }
            }
        }
        */
        
        //Pout << "pvs post, max Z = " << max(Z.internalField()) << ", min Z = " << min(Z.internalField()) << endl;

        Info << "Max PVS = " << max(pvS).value() << endl;
        Info << "Min PVS = " << min(pvS).value() << endl;

        /*
        volScalarField pv2S =
        rho * flamelets->pv2Source
        (
            runTime.deltaTValue(),
            Z,
            segZ2,
            normalizedC,
//            normalizedCForRR,
            segC2,
            ChiSt,
            tuCut,
            p,
            ShSource,
            pvS
        );
        */
       
        /*
        const scalarField& rhoSource = parcels.Srho();
        forAll(pvS, celli)
        {
            if(rhoSource[celli] > SMALL)
            {
                pvS[celli] = 0.0;
            }
              
        }
        */
