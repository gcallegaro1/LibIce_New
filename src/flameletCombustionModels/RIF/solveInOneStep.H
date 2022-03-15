        {

            Info << "Updating boundary temperature" << endl;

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
                    Info << "Air temperature is = " << Tnew << endl;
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

            Info << "Step 2, mixing" << endl;

    //      step 1, solve chemistry for half of the time step

            chemistry_.solve(regionMesh().time().deltaT().value());

            Info << "pChemistry_->solve(time, halfDeltaT)" << endl;

    //      step 2, solve diffusion problem in the entire time-step starting from the new compositions

            volScalarField T = thermo().T();
            Cp = thermo().Cp();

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

            for (label i = 0; i < Y_.size(); i++)
            {
                if (Y_[i].name() != inertSpecie_)
                {
                    volScalarField& Yi = Y_[i];

                    volScalarField laplacianY = fvc::laplacian(Yi);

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


                    volScalarField::Internal& RRiF = RRi;
                    scalarField& RRiFf = RRiF;
                    RRiFf = chemistry_.RR(i);

                    if(solveUpToMaxZ_ && i == 0)
                    {
                        
                        Info << "Reaction rate limited for Z > " << maxZ_ << endl;
                        
                        forAll(z, celli)
                        {
                            if(z[celli] > maxZ_)
                            {
                                RRi[celli] = 0.0;
                            }
                        }
                    }

                    solve
                    (
                        fvm::ddt(Yi)
                      - fvm::laplacian(0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0), Yi)
                      + (fvc::grad(Yi) & fvc::grad(0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0)))
                        ==
                        RRi/rho_,
                        "YiRIF"
                    );

/*
                    solve
                    (
                        fvm::ddt(Yi)
                      - 0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0) * fvm::laplacian(Yi)
                        ==
                        RRi/rho_,
                        "YiRIF"
                    );

*/

                    Yi.max(0.0);
                    Yi.correctBoundaryConditions();

                    Yt += Yi;


                    if
                    (
                        Yi.name() == "NO"
                    )
                    {
                        RRNO_ +=
                        RRi
                        - rho_ * (fvc::grad(Yi) & fvc::grad(0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0)))
                        + rho_ * fvc::laplacian(0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0), Yi);
                    }

                    if
                    (
                        Yi.name() == "NO2"
                    )
                    {
                        RRNO2_ +=
                        RRi
                        - rho_ * (fvc::grad(Yi) & fvc::grad(0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0)))
                        + rho_ * fvc::laplacian(0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0), Yi);
                    }

                    if
                    (
                        Yi.name() == "N2O"
                    )
                    {
                        RRN2O_ +=
                        RRi
                        - rho_ * (fvc::grad(Yi) & fvc::grad(0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0)))
                        + rho_ * fvc::laplacian(0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0), Yi);
                    }


                    forAll(RRSpeciesIndexes_, j)
                    {
                        if(i == RRSpeciesIndexes_[j])
                        {
                            RRSpecies_[j] += RRi[i]
                            - rho_ * (fvc::grad(Yi) & fvc::grad(0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0)))
                            + rho_ * fvc::laplacian(0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0), Yi);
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

            
            solve
            (
                    fvm::ddt(hs)
                  - fvm::laplacian(0.5 * Chi() * dimensionedScalar("one", dimLength*dimLength, 1.0) ,hs)
                  + (fvc::grad(hs) & fvc::grad(0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0)))
                    ==
                    Shs/rho_ + dpdt/rho_,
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

        }


        RIFSoot_->calculateFlamelet();

