        {

            label tmpSolverPerfDebug = solverPerformance::debug;
            if(!equationsInLog_)
            {
                solverPerformance::debug = 0;
            }

            if(regionMesh().foundObject<volScalarField>("T"))
            {
                volScalarField& Tt = const_cast<volScalarField&>
                (
                    regionMesh().lookupObject<volScalarField>("T")
                );

                volScalarField::Boundary& bTt = Tt.boundaryFieldRef();

                forAll(Tt.boundaryField()[airPatch], facei)
                {
                    scalar Told = Tt.boundaryField()[airPatch][facei];
                    scalar& Tnew = bTt[airPatch][facei];

                    Tnew = Told + dpdtAv()/Cp.boundaryField()[airPatch][facei]/rho_.boundaryField()[airPatch][facei] * regionMesh().time().deltaT().value();
                    //Info << "Air temperature is = " << Tnew << endl;
                    Info << "Flamelet " << index() <<  ", updating boundary temperature, T = " << Tnew << endl;

                }

                thermo_.correct();

            }

            volScalarField dpdt
            (
                IOobject
                (
                    "dpdt" + Foam::name(flameletIndex_),
                    regionMesh().time().timeName(),
                    regionMesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                regionMesh(),
                dimensionedScalar
                (
                    "dpdtAv",
                    dimPressure/dimTime,
                    dpdtAv()
                ),
                zeroGradientFvPatchScalarField::typeName
            );


            chemistry_.solve(regionMesh().time().deltaT().value());

            //volScalarField T = thermo().T();
            //Cp = thermo().Cp();

            // species equation

            volScalarField Yt = 0.0 * Y_[0];
            label inertIndex = -1;

            scalarField z(Chi_.size(), 0.0);

            if(solveUpToMaxZ_)
            {
                forAll(z, celli)
                {
                    z[celli] = regionMesh().C()[celli].x();
                }
            }

            forAll(RRNO_, celli)
            {
                RRNO_[celli] = 0.0;
                RRNO2_[celli] = 0.0;
                RRN2O_[celli] = 0.0;
            }


            RRNO_.correctBoundaryConditions();
            RRNO2_.correctBoundaryConditions();
            RRN2O_.correctBoundaryConditions();

            forAll(RRSpecies_, i)
            {
                RRSpecies_[i] = 0.0;
                RRSpecies_[i].correctBoundaryConditions();
            }
            
            Info << "Flamelet " << index() << ", solving species" << endl;
            
            for (label i = 0; i < Y_.size(); i++)
            {
                if (Y_[i].name() != inertSpecie_)
                {
                    volScalarField& Yi = Y_[i];
                    
                    /*
                    volScalarField RRi
                    (
                        IOobject
                        (
                            "RRi"+Yi.name(),
                            regionMesh().time().timeName(),
                            regionMesh(),
                            IOobject::NO_READ,
                            IOobject::NO_WRITE
                        ),
                        regionMesh(),
                        dimensionedScalar("zero", dimDensity/dimTime, 0.0),
                        zeroGradientFvPatchScalarField::typeName
                    );
                    */

                    volScalarField::Internal& RRiF = RR_[i];
                    scalarField& RRiFf = RRiF;
                    RRiFf = chemistry_.RR(i);

                    if(solveUpToMaxZ_  )
                    {
                        if(i == 0)
                        {
                            Info << "Reaction rate limited for Z > " << maxZ_ << endl;
                        }
                        
                        forAll(z, celli)
                        {
                            if(z[celli] > maxZ_)
                            {
                                RR_[i][celli] = 0.0;
                            }
                        }
                    }

                    solve
                    (
                        fvm::ddt(Yi)
                      - fvm::laplacian(0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0), Yi)
                      + (fvc::grad(Yi) & fvc::grad(0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0)))
                        ==
                        RR_[i]/rho_,
                        "YiRIF"
                    );

                    Yi.max(0.0);
                    Yi.correctBoundaryConditions();

                    Yt += Yi;

                    if
                    (
                        Yi.name() == "NO"
                    )
                    {
                        forAll(RRNO_, celli)
                        {
                            RRNO_[celli] = RR_[i][celli];
                        }
                    }

                    if
                    (
                        Yi.name() == "NO2"
                    )
                    {
                        forAll(RRNO2_, celli)
                        {
                            RRNO2_[celli] = RR_[i][celli];
                        }                        
                    }

                    if
                    (
                        Yi.name() == "N2O"
                    )
                    {
                        forAll(RRN2O_, celli)
                        {
                            RRN2O_[celli] = RR_[i][celli];
                        }
                    }

                    forAll(RRSpeciesIndexes_, j)
                    {
                        if(i == RRSpeciesIndexes_[j])
                        {
                            RRSpecies_[j] += RR_[i];
                            Info << "Species, " << Y_[i].name() << ", max RR = " << max(RRSpecies_[j]).value() << ", min RR = " << min(RRSpecies_[j]).value() << endl;
                        }
                    }

                }
                else
                {
                    inertIndex = i;
                }
            }

//            Info << "  species solved 2 " << endl;

            Y_[inertIndex] = scalar(1) - Yt;

            volScalarField& hs = thermo().he();

            volScalarField Shs = chemistry_.Qdot()();

            if(solveUpToMaxZ_)
            {
                forAll(z, celli)
                {
                    if(z[celli] > maxZ_)
                    {
                        Shs[celli] = 0.0;
                    }
                }
            }
            
            scalar dpdtCoef = 1.0;
            
            if(!includeDpDt_)
            {
                dpdtCoef = 0;
            }

            Info << "Flamelet " << index() << ", solving energy" << endl;
            
            solve
            (
                fvm::ddt(hs)
              - fvm::laplacian(0.5 * Chi() * dimensionedScalar("one", dimLength*dimLength, 1.0) ,hs)
              + (fvc::grad(hs) & fvc::grad(0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0)))
                ==
                Shs/rho_ + dpdtCoef * dpdt/rho_,
                "TRIF"
            );
            
            
            /*
            solve
            (
                    fvm::ddt(hs)
                  - 0.5 * Chi() * dimensionedScalar("one", dimLength*dimLength, 1.0) * fvm::laplacian(hs)
                    ==
                    Shs/rho_ + dpdt/rho_,
                    "TRIF"
            );
            */

            hs.correctBoundaryConditions();
            thermo_.correct();
            rho_  = thermo_.rho();

            if(!equationsInLog_)
            {
                solverPerformance::debug = tmpSolverPerfDebug;
            }
        }


        RIFSoot_->calculateFlamelet();

