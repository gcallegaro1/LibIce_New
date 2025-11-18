
        const volScalarField& pvForPVS = const_cast<volScalarField&>
        (mesh.lookupObject<volScalarField>(fieldNameForPvSource));

        //Pout << "pvs pre, max Z = " << max(Z.internalField()) << ", min Z = " << min(Z.internalField()) << endl;

        volScalarField pvS
        (
            "pvSource",
            flamelets->pvSource
            (
                runTime.deltaTValue(),
                Z,
                segZ2,
                pvForPVS,
                segC2,
                ChiSt,
                Tu,
                p,
                rho,
                Y,
                h,
                ShSource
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

        /*volScalarField pv2S =
        rho * flamelets->pv2Source
        (
            runTime.deltaTValue(),
            Z,
            segZ2,
            normalizedC,
            segC2,
            ChiStForLib,
            tuCut,
            p,
            ShSource,
            pvS
        );

        Info << "Calling pvSource, max Z = " << max(Z.internalField()) << ", min Z = " << min(Z.internalField())
                    << ", max Tu = " << max(Tu.internalField()) << ", min Tu = " << min(Tu.internalField()) << endl;
                    */

        
        
