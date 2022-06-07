    PtrList<labelList> volumesForLt(ign.sites().size());
    forAll(volumesForLt, i)
    {
        volumesForLt.set(i, new labelList(0));
        
        XiEqStarIgnition[i] = 0;
        lTurbForIgnition[i] = 0;
        
        SuForIgnition[i] = 0;
        rhouForIgnition[i] = 0;
        rhobForIgnition[i] = 0;

        XiMeanIgnition[i] = 0;
        mutIgnition[i] = 0;
        kForIgnition[i] = 0;
        epsForIgnition[i] = 0;

        TbForIgnition[i] = 0;
        TuForIgnition[i] = 0;
        TForIgnition[i] = 0;
        muuForIgnition[i] = 0;
        kappauForIgnition[i] = 0;
        CpuForIgnition[i] = 0;
        uprimeForIgnition[i] = 0;
        tTurbForIgnition[i] = 0;
        
        EqvrForIgnition[i] = 0;
        actualEGRForIgnition[i] = 0;

        UForIgnition[i] = vector::zero;
    }

    forAll(mesh.C(), celli)
    {

        vector curCentre = mesh.C()[celli];

        forAll(volumesForLt, vi)
        {
            const ignitionSite& ignSite = ign.sites()[vi];
            vector location = ignSite.location();
            scalar diameter = ignSite.diameter();
            scalar flameRadius = monoDimFlameKernels[vi]().flameRadius();

            if(mag(curCentre - location) < max(cVol*diameter, flameRadius))
            {
                label curSize = volumesForLt[vi].size();
                volumesForLt[vi].setSize(curSize+1);
                volumesForLt[vi][curSize] = celli;
            }
        }
    }

    const volScalarField& k = turbulence->k()();

    volScalarField epsilon
    (
        IOobject
        (
            "epsCombModel",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimLength*dimLength/(dimTime*dimTime*dimTime), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    if(turbulenceModelType == "kOmegaSST")
    {
        const volScalarField& omegaTurbModel = const_cast<volScalarField&>
        (mesh.lookupObject<volScalarField>("omega"));
        scalar betaStar = 0.09;
        forAll(epsilon, celli)
        {
            epsilon[celli] =  betaStar*k[celli]*omegaTurbModel[celli];
        }
        epsilon.correctBoundaryConditions();

    }
    else
    {
        const volScalarField& epsTurbModel = turbulence->epsilon()();
        forAll(epsilon, celli)
        {
            epsilon[celli] = epsTurbModel[celli];
        }
        epsilon.correctBoundaryConditions();
    }

    const volScalarField& mut = turbulence->mut()();

   

    Info << "Pre average, XiEqStar max = " << max(XiEqStar).value() << ", XiEqStar min = " << min(XiEqStar).value() << endl;

    forAll(volumesForLt, i)
    {

        scalar massInVolume = 0;
        scalar kInVolume = 0;
        scalar epsInVolume = 0;
        scalar uprimeInVolume = 0;

        scalar SuInVolume = 0;
        scalar rhouInVolume = 0;
        scalar rhobInVolume = 0;

        scalar XiInVolume = 0;
        scalar XiEqStarInVolume = 0;
        scalar mutInVolume = 0;

        scalar TuInVolume = 0;
        scalar TbInVolume = 0;
        scalar TInVolume = 0;
        scalar muuInVolume = 0;
        scalar kuInVolume = 0;

        scalar CpuInVolume = 0;
        scalar tTurbInVolume = 0;
        
        scalar EqvrInVolume = 0;
        scalar actualEGRInVolume = 0;
    
        vector UInVolume = vector::zero;

        forAll(volumesForLt[i], j)
        {
            label curCell = volumesForLt[i][j];

            scalar bCell = max(b[curCell], 0);

            massInVolume += bCell*rho[curCell]*mesh.V()[curCell];
            kInVolume += bCell*rho[curCell]*mesh.V()[curCell]*k[curCell];
            epsInVolume += bCell*rho[curCell]*mesh.V()[curCell]*epsilon[curCell];
            SuInVolume += bCell*rho[curCell]*mesh.V()[curCell]*SuLimit[curCell];
            uprimeInVolume += bCell*rho[curCell]*mesh.V()[curCell]*::sqrt(2.0/3.0*k[curCell]);
            tTurbInVolume += bCell*rho[curCell]*mesh.V()[curCell]*k[curCell]/(epsilon[curCell]+SMALL);

            rhouInVolume += bCell*rho[curCell]*mesh.V()[curCell]*rhou[curCell];
            rhobInVolume += bCell*rho[curCell]*mesh.V()[curCell]*rhob[curCell];

            XiInVolume += bCell*rho[curCell]*mesh.V()[curCell]*Xi[curCell];
            XiEqStarInVolume += bCell*rho[curCell]*mesh.V()[curCell]*XiEqStar[curCell];

            mutInVolume += bCell*rho[curCell]*mesh.V()[curCell]*mut[curCell];

            TuInVolume += bCell*rho[curCell]*mesh.V()[curCell]*Tu[curCell];
            TbInVolume += bCell*rho[curCell]*mesh.V()[curCell]*Tb[curCell];
            TInVolume += bCell*rho[curCell]*mesh.V()[curCell]*T[curCell];
            muuInVolume += bCell*rho[curCell]*mesh.V()[curCell]*muu[curCell];
            kuInVolume += bCell*rho[curCell]*mesh.V()[curCell]*kappau[curCell];
            CpuInVolume += bCell*rho[curCell]*mesh.V()[curCell]*Cpu[curCell];

            EqvrInVolume += bCell*rho[curCell]*mesh.V()[curCell]*Eqvr[curCell];
            actualEGRInVolume += bCell*rho[curCell]*mesh.V()[curCell]*actualEGR[curCell];
            UInVolume += bCell*rho[curCell]*mesh.V()[curCell]*U[curCell];

        }

        reduce(massInVolume, sumOp<scalar>());

        Info << "MassInVolume = " << massInVolume << endl;

        if(massInVolume > SMALL)
        {

            reduce(kInVolume, sumOp<scalar>());
            reduce(epsInVolume, sumOp<scalar>());
            reduce(uprimeInVolume, sumOp<scalar>());
            reduce(tTurbInVolume, sumOp<scalar>());

            reduce(rhouInVolume, sumOp<scalar>());
            reduce(rhobInVolume, sumOp<scalar>());
            reduce(XiInVolume, sumOp<scalar>());
            reduce(XiEqStarInVolume, sumOp<scalar>());
            reduce(mutInVolume, sumOp<scalar>());
            reduce(SuInVolume, sumOp<scalar>());

            reduce(TuInVolume, sumOp<scalar>());
            reduce(TbInVolume, sumOp<scalar>());
            reduce(TInVolume, sumOp<scalar>());
            reduce(muuInVolume, sumOp<scalar>());

            reduce(kuInVolume, sumOp<scalar>());
            reduce(CpuInVolume, sumOp<scalar>());

            reduce(EqvrInVolume, sumOp<scalar>());
            reduce(actualEGRInVolume, sumOp<scalar>());

            reduce(UInVolume, sumOp<vector>());

            kInVolume /= massInVolume;
            epsInVolume /= massInVolume;

            lTurbForIgnition[i] = ::pow(0.09, 0.75) * ::pow(kInVolume, 1.5)/epsInVolume; //
            SuForIgnition[i] = SuInVolume / massInVolume; //
            rhouForIgnition[i] = rhouInVolume/massInVolume; //
            rhobForIgnition[i] = rhobInVolume/massInVolume; //

            XiMeanIgnition[i] = XiInVolume/massInVolume; //
            XiEqStarIgnition[i] = XiEqStarInVolume/massInVolume; //

            mutIgnition[i] = mutInVolume/massInVolume; //
            kForIgnition[i] = kInVolume; //
            epsForIgnition[i] = epsInVolume; //

            TuForIgnition[i] = TuInVolume/massInVolume; //
            TbForIgnition[i] = TbInVolume/massInVolume; //
            TForIgnition[i] = TInVolume/massInVolume; //
            muuForIgnition[i] = muuInVolume/massInVolume; //
            kappauForIgnition[i] = kuInVolume/massInVolume; //
            CpuForIgnition[i] = CpuInVolume/massInVolume; //
            uprimeForIgnition[i] = uprimeInVolume/massInVolume; //
            tTurbForIgnition[i] = tTurbInVolume/massInVolume; //
            
            EqvrForIgnition[i] = EqvrInVolume/massInVolume; //
            actualEGRForIgnition[i] = actualEGRInVolume/massInVolume; //

            if(includeGasFlow)
            {
                UForIgnition[i] = UInVolume/massInVolume; //
            }
        }
        else
        {

            massInVolume = 0;
            kInVolume = 0;
            epsInVolume = 0;
            uprimeInVolume = 0;

            SuInVolume = 0;
            rhouInVolume = 0;
            rhobInVolume = 0;

            XiInVolume = 0;
            XiEqStarInVolume = 0;
            mutInVolume = 0;

            TuInVolume = 0;
            TbInVolume = 0;
            TInVolume = 0;
            muuInVolume = 0;
            kuInVolume = 0;

            CpuInVolume = 0;
            tTurbInVolume = 0;
        
            EqvrInVolume = 0;
            actualEGRInVolume = 0;
        
            UInVolume = vector::zero;

            forAll(volumesForLt[i], j)
            {
                label curCell = volumesForLt[i][j];

                scalar bCell = 1;

                massInVolume += bCell*rho[curCell]*mesh.V()[curCell];
                kInVolume += bCell*rho[curCell]*mesh.V()[curCell]*k[curCell];
                epsInVolume += bCell*rho[curCell]*mesh.V()[curCell]*epsilon[curCell];
                SuInVolume += bCell*rho[curCell]*mesh.V()[curCell]*SuLimit[curCell];
                uprimeInVolume += bCell*rho[curCell]*mesh.V()[curCell]*::sqrt(2.0/3.0*k[curCell]);
                tTurbInVolume += bCell*rho[curCell]*mesh.V()[curCell]*k[curCell]/(epsilon[curCell]+SMALL);

                rhouInVolume += bCell*rho[curCell]*mesh.V()[curCell]*rhou[curCell];
                rhobInVolume += bCell*rho[curCell]*mesh.V()[curCell]*rhob[curCell];

                XiInVolume += bCell*rho[curCell]*mesh.V()[curCell]*Xi[curCell];
                XiEqStarInVolume += bCell*rho[curCell]*mesh.V()[curCell]*XiEqStar[curCell];

                mutInVolume += bCell*rho[curCell]*mesh.V()[curCell]*mut[curCell];

                TuInVolume += bCell*rho[curCell]*mesh.V()[curCell]*Tu[curCell];
                TbInVolume += bCell*rho[curCell]*mesh.V()[curCell]*Tb[curCell];
                TInVolume += bCell*rho[curCell]*mesh.V()[curCell]*T[curCell];
                muuInVolume += bCell*rho[curCell]*mesh.V()[curCell]*muu[curCell];
                kuInVolume += bCell*rho[curCell]*mesh.V()[curCell]*kappau[curCell];
                CpuInVolume += bCell*rho[curCell]*mesh.V()[curCell]*Cpu[curCell];

                EqvrInVolume += bCell*rho[curCell]*mesh.V()[curCell]*Eqvr[curCell];
                actualEGRInVolume += bCell*rho[curCell]*mesh.V()[curCell]*actualEGR[curCell];
                UInVolume += bCell*rho[curCell]*mesh.V()[curCell]*U[curCell];

            }

            reduce(massInVolume, sumOp<scalar>());

            reduce(kInVolume, sumOp<scalar>());
            reduce(epsInVolume, sumOp<scalar>());
            reduce(uprimeInVolume, sumOp<scalar>());
            reduce(tTurbInVolume, sumOp<scalar>());

            reduce(rhouInVolume, sumOp<scalar>());
            reduce(rhobInVolume, sumOp<scalar>());
            reduce(XiInVolume, sumOp<scalar>());
            reduce(XiEqStarInVolume, sumOp<scalar>());
            reduce(mutInVolume, sumOp<scalar>());
            reduce(SuInVolume, sumOp<scalar>());


            reduce(TuInVolume, sumOp<scalar>());
            reduce(TbInVolume, sumOp<scalar>());
            reduce(TInVolume, sumOp<scalar>());
            reduce(muuInVolume, sumOp<scalar>());

            reduce(kuInVolume, sumOp<scalar>());
            reduce(CpuInVolume, sumOp<scalar>());

            reduce(EqvrInVolume, sumOp<scalar>());
            reduce(actualEGRInVolume, sumOp<scalar>());

            reduce(UInVolume, sumOp<vector>());

            kInVolume /= massInVolume;

            epsInVolume += SMALL;
            epsInVolume /= massInVolume;

            lTurbForIgnition[i] = ::pow(0.09, 0.75) * ::pow(kInVolume, 1.5)/(epsInVolume+SMALL); //

            SuForIgnition[i] = SuInVolume / massInVolume; //
            rhouForIgnition[i] = rhouInVolume/massInVolume; //
            rhobForIgnition[i] = rhobInVolume/massInVolume; //

            XiMeanIgnition[i] = XiInVolume/massInVolume; //
            XiEqStarIgnition[i] = XiEqStarInVolume/massInVolume; //

            mutIgnition[i] = mutInVolume/massInVolume; //
            kForIgnition[i] = kInVolume; //
            epsForIgnition[i] = epsInVolume; //

            TuForIgnition[i] = TuInVolume/massInVolume; //
            TbForIgnition[i] = TbInVolume/massInVolume; //
            TForIgnition[i] = TInVolume/massInVolume; //
            muuForIgnition[i] = muuInVolume/massInVolume; //
            kappauForIgnition[i] = kuInVolume/massInVolume; //
            CpuForIgnition[i] = CpuInVolume/massInVolume; //
            uprimeForIgnition[i] = ::sqrt(2.0/3.0 * kForIgnition[i]); //
            tTurbForIgnition[i] = tTurbInVolume/massInVolume; //

            EqvrForIgnition[i] = EqvrInVolume/massInVolume; //
            actualEGRForIgnition[i] = actualEGRInVolume/massInVolume; //

            if(includeGasFlow)
            {
                UForIgnition[i] = UInVolume/massInVolume; //
            }

        }

    }

    Info << "Average lTurbForIgnition = " << lTurbForIgnition[0] << endl;
    Info << "Average SuForIgnition = " << SuForIgnition[0] << endl;
    Info << "Average rhouForIgnition = " << rhouForIgnition[0] << endl;
    Info << "Average rhobForIgnition = " << rhobForIgnition[0] << endl;

    Info << "Average XiMeanIgnition = " << XiMeanIgnition[0] << endl;
    Info << "Average XiEqStarIgnition = " << XiEqStarIgnition[0] << endl;

    Info << "Average EqvrForIgnition = " << EqvrForIgnition[0] << endl;
    Info << "Average actualEGRForIgnition = " << actualEGRForIgnition[0] << endl;

    /*
    Pout << "Average TbForIgnition = " << TbForIgnition[0] << endl;
    Pout << "Average TuForIgnition = " << TuForIgnition[0] << endl;
    Pout << "Average TForIgnition = " << TForIgnition[0] << endl;

    Pout << "Average kForIgnition = " << kForIgnition[0] << endl;
    Pout << "Average epsForIgnition = " << epsForIgnition[0] << endl;
    Pout << "Average uprimeForIgnition = " << uprimeForIgnition[0] << endl;
    Pout << "Average tTurbForIgnition = " << tTurbForIgnition[0] << endl;

    Pout << "Average UForIgnition = " << UForIgnition[0] << endl;
    */
