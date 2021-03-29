        {
            if(verbose_)
            {
                Info << "Updating boundary temperature" << endl;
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
                    if(verbose_)
                    {
                        Info << "Air temperature is = " << Tnew << endl;
                    }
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

            pvSource_ =
            fcl_->pvSource
            (
                regionMesh().time().deltaTValue()*.5,
                zForLibrary_,
                z2ForLibrary_,
                normalizedC_,
                c2ForLibrary_,
                chiForLibrary_,
                Tu_,
                p_,
                rho_,
                Y_,
                h_,
                shSourceForLibrary_
            )/rho_;

            //volScalarField ChiLimited = Chi();

            surfaceScalarField phic
            (
                IOobject
                (
                    "phic",
                    regionMesh().time().timeName(),
                    regionMesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                fvc::interpolate
                (
                    fvc::grad
                    (
                        0.5*Chi() * dimensionedScalar("one", dimLength*dimLength, 1.0)
                    )
                )
                &
                regionMesh().Sf()
            );

            if(solveUpToMaxZ_)
            {
                forAll(zForLibrary_, celli)
                {
                    if(zForLibrary_[celli] > maxZ_)
                    {
                        pvSource_[celli] = 0.0;
                    }
                }
            }

            forAll(zForLibrary_, celli)
            {
                if(zForLibrary_[celli] > zMaxForRR_)
                {
                    Chi()[celli] = 0.0;
                    pvSource_[celli] = 0.0;
                }

                if(solveUpToMaxZ_)
                {
                    if
                    (
                        Chi()[celli] < SMALL
                    )
                    {
                        pvSource_[celli] = 0.0;
                    }
                }
            }

            c_ += 0.5*pvSource_*regionMesh().time().deltaT();

            if(fcl_->useNormalizedC())
            {

                forAll(c_, celli)
                {
                    if(c_[celli] < 0)
                    {
                        normalizedC_[celli] = 0.0;
                        c_[celli] = 0;
                    }
                    if(c_[celli] > cMax_[celli])
                    {
                        normalizedC_[celli] = 1.0;
                        c_[celli] = 1.0;
                    }
                }

                normalizedC_ = c_;
            }
            else
            {
                normalizedC_ = (c_)/((cMax_ - c0_)+SMALL);

                forAll(c_, celli)
                {
                    c_[celli] = max(0.0, min(c_[celli], cMax_[celli]-c0_[celli]));
                }
            }

            c_.correctBoundaryConditions();
            normalizedC_.correctBoundaryConditions();

            forAll(c_, celli)
            {
                c_.oldTime()[celli] = c_[celli];
            }


            fvScalarMatrix cEqn
            (
                fvm::ddt(c_)
              - fvm::laplacian(0.5 / Scc_ * Chi() * dimensionedScalar("one", dimLength*dimLength, 1.0), c_)
              + (fvc::grad(c_) & fvc::grad(0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0)))
//              + fvm::div(phic , c_) - fvm::SuSp(fvc::laplacian(0.5 * Chi() * dimensionedScalar("one", dimLength*dimLength, 1.0) ), c_)
            );

            solverPerformance cSolve = cEqn.solve("YiRIF");

            if(fcl_->useNormalizedC())
            {

                forAll(c_, celli)
                {
                    if(c_[celli] < 0)
                    {
                        normalizedC_[celli] = 0.0;
                        c_[celli] = 0;
                    }
                    if(c_[celli] > cMax_[celli])
                    {
                        normalizedC_[celli] = 1.0;
                        c_[celli] = 1.0;
                    }
                }

                normalizedC_ = c_;
            }
            else
            {
                normalizedC_ = (c_)/((cMax_ - c0_)+SMALL);

                forAll(c_, celli)
                {
                    c_[celli] = max(0.0, min(c_[celli], cMax_[celli]-c0_[celli]));
                }
            }

            c_.correctBoundaryConditions();
            normalizedC_.correctBoundaryConditions();


            pvSource_ =
            fcl_->pvSource
            (
                regionMesh().time().deltaTValue()*.5,
                zForLibrary_,
                z2ForLibrary_,
                normalizedC_,
                c2ForLibrary_,
                chiForLibrary_,
                Tu_,
                p_,
                rho_,
                Y_,
                h_,
                shSourceForLibrary_
            )/rho_;


            c_ += 0.5*pvSource_*regionMesh().time().deltaT();

            if(fcl_->useNormalizedC())
            {

                forAll(c_, celli)
                {
                    if(c_[celli] < 0)
                    {
                        normalizedC_[celli] = 0.0;
                        c_[celli] = 0;
                    }
                    if(c_[celli] > cMax_[celli])
                    {
                        normalizedC_[celli] = 1.0;
                        c_[celli] = 1.0;
                    }
                }

                normalizedC_ = c_;
            }
            else
            {
                normalizedC_ = (c_)/((cMax_ - c0_)+SMALL);

                forAll(c_, celli)
                {
                    c_[celli] = max(0.0, min(c_[celli], cMax_[celli]-c0_[celli]));
                }
            }

            c_.correctBoundaryConditions();
            normalizedC_.correctBoundaryConditions();

            cMax_ = fcl_->cMax
            (
                regionMesh().time().deltaTValue(),
                zForLibrary_,
                z2ForLibrary_,
                normalizedC_,
                c2ForLibrary_,
                chiForLibrary_,
                Tu_,
                p_,
                shSourceForLibrary_
            );

            c0_ = fcl_->c0
            (
                regionMesh().time().deltaTValue(),
                zForLibrary_,
                z2ForLibrary_,
                normalizedC_,
                c2ForLibrary_,
                chiForLibrary_,
                Tu_,
                p_,
                shSourceForLibrary_
            );

            if(fcl_->useNormalizedC())
            {

                forAll(c_, celli)
                {
                    if(c_[celli] < 0)
                    {
                        normalizedC_[celli] = 0.0;
                        c_[celli] = 0;
                    }
                    if(c_[celli] > cMax_[celli])
                    {
                        normalizedC_[celli] = 1.0;
                        c_[celli] = 1.0;
                    }
                }

                normalizedC_ = c_;
            }
            else
            {
                normalizedC_ = (c_)/((cMax_ - c0_)+SMALL);

                forAll(c_, celli)
                {
                    c_[celli] = max(0.0, min(c_[celli], cMax_[celli]-c0_[celli]));
                }
            }

            c_.correctBoundaryConditions();
            normalizedC_.correctBoundaryConditions();


            if(verbose_)
            {
                Info << "Flamelet: " << index() <<  ", max normalized C = " << max(normalizedC_).value() <<  ", min normalized C = " << min(normalizedC_).value() << endl;
            }

            fcl_->updateComposition
            (
                Y_,
                Youtput_,
                zForLibrary_,
                z2ForLibrary_,
                normalizedC_,
                c2ForLibrary_,
                chiForLibrary_,
                Tu_,
                p_
            );

            virtualFuelZ_ == Y_[fuelIndex_];
            virtualO2Z_ == Y_[o2Index_];
            virtualCO2Z_ == Y_[co2Index_];
            virtualCOZ_ == Y_[coIndex_];
            virtualH2OZ_ == Y_[h2oIndex_];
            virtualN2Z_ == Y_[n2Index_];
            virtualH2Z_ == Y_[h2Index_];

            volScalarField& hs = thermo().he();

            if(!constantPressure_)
            {

                solve
                (
                    fvm::ddt(h_)
                  - fvm::laplacian(0.5 * Chi() * dimensionedScalar("one", dimLength*dimLength, 1.0), h_)
                  + (fvc::grad(h_) & fvc::grad(0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0)))
                  ==
                    dpdt/rho_,
                    "TRIF"
                );
            }
            computeRhou();

            if(!constantPressure_)
            {
                solve
                (
                    fvm::ddt(hu_)
                  - fvm::laplacian(0.5 * Chi() * dimensionedScalar("one", dimLength*dimLength, 1.0), hu_)
                  + (fvc::grad(hu_) & fvc::grad(0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0)))
                  ==
                    dpdt/rhou_,
                    "TRIF"
                );
            }

            updateHHu();

            hs.correctBoundaryConditions();


            if(computeNOx_)
            {
                volScalarField normalizedNOx("normalizedNOx", NOx_/(maxNOx_+SMALL));

                maxNOx_ = NOxLib_->NOxMax
                (
                    regionMesh().time().deltaTValue(),
                    zForLibrary_,
                    z2ForLibrary_,
                    normalizedC_,
                    c2ForLibrary_,
                    chiForLibrary_,
                    Tu_,
                    p_,
                    shSourceForLibrary_
                );

                volScalarField NOxRRFromC =
                (
                    NOxLib_->NOxSourceFromC
                    (
                        regionMesh().time().deltaTValue(),
                        zForLibrary_,
                        z2ForLibrary_,
                        normalizedC_,
                        c2ForLibrary_,
                        chiForLibrary_,
                        Tu_,
                        p_,
                        rho_,
                        normalizedNOx,
                        Y_,
                        h_,
                        shSourceForLibrary_
                    )
                );

                volScalarField NOxRRFromNOx =
                (
                    NOxLib_->NOxSourceFromNOx
                    (
                        regionMesh().time().deltaTValue(),
                        zForLibrary_,
                        z2ForLibrary_,
                        normalizedNOx,
                        c2ForLibrary_,
                        chiForLibrary_,
                        Tu_,
                        p_,
                        rho_,
                        Y_,
                        h_,
                        shSourceForLibrary_
                    )
                );

                volScalarField RRNOxLib("RRNOxLib", 0.0*NOxRRFromC);

                forAll(NOx_, celli)
                {

                    RRNOxLib[celli] = 0.0;

    //                if(normalizedC_[celli] > .99)
                    if(normalizedNOx[celli] > 1e-3)
                    {
                        RRNOxLib[celli] = NOxRRFromNOx[celli];
                    }
                    else
                    {
                        RRNOxLib[celli] = NOxRRFromC[celli];
                    }

                    if(normalizedNOx[celli] > .99)
                    {
                        RRNOxLib[celli] = 0.0;
                    }

                    if(NOx_[celli] > maxNOx_[celli])
                    {
                        RRNOxLib[celli] = 0.0;
                    }

                    if(zForLibrary_[celli] > fcl_->ZMaxForLibrary())
                    {
                        RRNOxLib[celli] = 0.0;
                    }

                    if(zForLibrary_[celli] < fcl_->ZMinForLibrary())
                    {
                        RRNOxLib[celli] = 0.0;
                    }

                }

                solve
                (
                    fvm::ddt(NOx_)
                  - fvm::laplacian(0.5 / Scc_ * Chi() * dimensionedScalar("one", dimLength*dimLength, 1.0), NOx_)
                  + (fvc::grad(NOx_) & fvc::grad(0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0)))
                  ==
                    (RRNOxLib)/rho_,
                    "NOxRIF"
                );

                forAll(RRNO_, celli)
                {
                    RRNO_[celli] = RRNOxLib[celli];
                }
                RRNO_.correctBoundaryConditions();

            }


            rho_  = thermo_.rho();
            volScalarField::Boundary& brho = rho_.boundaryFieldRef();

            forAll(rho_.boundaryField(), patchi)
            {
                forAll(rho_.boundaryField()[patchi], facei)
                {
                    gasHThermoPhysics rhoMixture = 0.0*gasProperties_[0];

                    forAll(Y_, i)
                    {
                        rhoMixture += Y_[i].boundaryField()[patchi][facei]/gasProperties_[i].W()*gasProperties_[i];
                    }

                    brho[patchi][facei] = rhoMixture.rho(p_.boundaryField()[patchi][facei], T_.boundaryField()[patchi][facei]);

                }
            }

        }

        RIFSoot_->calculateFlamelet();
