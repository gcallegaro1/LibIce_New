        {

            Info << "Updating boundary temperature" << endl;


            if(regionMesh().foundObject<volScalarField>("T"))
            {
                volScalarField& Tt = const_cast<volScalarField&>
                (
                    regionMesh().lookupObject<volScalarField>("T")
                );

                forAll(Tt.boundaryField()[airPatch], facei)
                {
                    scalar Told = Tt.boundaryField()[airPatch][facei];
                    scalar& Tnew = Tt.boundaryField()[airPatch][facei];

//                    Tnew = Told + dpdtAv()/Cp.boundaryField()[airPatch][facei]/rho_.boundaryField()[airPatch][facei] * regionMesh().time().deltaT().value();
                    Tnew = Told + dpdt.boundaryField()[airPatch][facei]/Cp.boundaryField()[airPatch][facei]/rho_.boundaryField()[airPatch][facei] * regionMesh().time().deltaT().value();
//                    Info << "Air temperature is = " << Tnew << endl;

/*
                    Pout << "air temperature is = " << Tnew << ", density = " << rho_.boundaryField()[airPatch][facei] << ", pressure = " << p_.boundaryField()[airPatch][facei]
                        << ", ip = " << p_.internalField()[0] << ", pav = " << pAv() << endl;
*/
                }

            }



            label globalSize = rho_.size();

            reduce(globalSize, sumOp<label>());

            scalarField globalHs(globalSize, 0.0);
            scalarField globalP(globalSize, 0.0);
            scalarField globalRho(globalSize, 0.0);
            scalarField globalHc(globalSize, 0.0);
            scalarField globalT(globalSize, 0.0);

            PtrList<scalarField> globalY(Y_.size());
            PtrList<scalarField> globalRR(Y_.size());

            forAll(globalY, kk)
            {
                globalY.set
                (
                    kk,
                    new scalarField(globalSize, 0.0)
                );
                globalRR.set
                (
                    kk,
                    new scalarField(globalSize, 0.0)
                );
            }

            label rhoSize = rho_.size();
            label minRhoSize = rho_.size();
            labelList procSizes(Pstream::nProcs(),0);

            procSizes[Pstream::myProcNo()] = rhoSize;

            reduce(procSizes, sumOp<labelList>());

/*
            forAll(procSizes, kk)
            {
                reduce(procSizes[kk], sumOp<label>());
            }
*/

            label startInGlobal = 0;

            for(label kk = 1; kk <= Pstream::myProcNo(); kk++)
            {
                startInGlobal += procSizes[kk-1];
            }

            label localProcIndex = 0;

            volScalarField hc = thermo().hc();

            for(label kk = startInGlobal; kk < startInGlobal+rhoSize; kk++)
            {

                globalHs[kk] = thermo().he()[localProcIndex];
                globalP[kk] = p_[localProcIndex];
                globalRho[kk] = rho_[localProcIndex];
                globalHc[kk] = hc[localProcIndex];
//                globalT[kk] = thermo().T()[localProcIndex];
                globalT[kk] = TcorrEvap[localProcIndex];

                for(label ns = 0; ns < Y_.size(); ns++)
                {
                    globalY[ns][kk] = Y_[ns][localProcIndex];
                }

                localProcIndex++;

            }

            labelList globalLabels(globalHs.size(), -1);

            reduce(globalHs,sumOp<scalarField>());
            reduce(globalP,sumOp<scalarField>());
            reduce(globalRho,sumOp<scalarField>());
            reduce(globalHc,sumOp<scalarField>());
            reduce(globalT,sumOp<scalarField>());

            for(label ns = 0; ns < Y_.size(); ns++)
            {
                reduce(globalY[ns],sumOp<scalarField>());
            }

            forAll(globalHs, kk)
            {

                globalLabels[kk] = kk;

            }

            scalarField procHs(rhoSize, 0.0);
            scalarField procP(rhoSize, 0.0);
            scalarField procRho(rhoSize, 0.0);
            scalarField procHc(rhoSize, 0.0);
            scalarField procT(rhoSize, 0.0);

            PtrList<scalarField> procY(Y_.size());
            PtrList<scalarField> procRR(Y_.size());

            forAll(procY, kk)
            {
                procY.set
                (
                    kk,
                    new scalarField(rhoSize, 0.0)
                );
                procRR.set
                (
                    kk,
                    new scalarField(rhoSize, 0.0)
                );
            }

            labelList procLabels(0);
            boolList isOccupied(globalLabels.size(), false);

            {

                label i = Pstream::myProcNo();
                label actualSize = 0;

                reduce(minRhoSize, minOp<label>());

                while(actualSize < minRhoSize)
                {
                    label curSize = procLabels.size();

                    procLabels.setSize(curSize+1);
                    procLabels[curSize] = globalLabels[i];

                    procHs.setSize(curSize+1);
                    procP.setSize(curSize+1);
                    procRho.setSize(curSize+1);
                    procHc.setSize(curSize+1);
                    procT.setSize(curSize+1);

                    forAll(procY, ns)
                    {
                        procY[ns].setSize(curSize+1);
                    }

                    procHs[curSize] = globalHs[i];
                    procP[curSize] = globalP[i];
                    procRho[curSize] = globalRho[i];
                    procHc[curSize] = globalHc[i];
                    procT[curSize] = globalT[i];

                    scalar sumPhi = 0;

                    forAll(globalY, ns)
                    {
                        procY[ns][curSize] = globalY[ns][i];
                    }

                    isOccupied[i] = true;
                    i+=Pstream::nProcs();
                    actualSize++;
                }
            }

            scalarField freeprocHs(0);
            scalarField freeprocP(0);
            scalarField freeprocRho(0);
            scalarField freeprocHc(0);
            scalarField freeprocT(0);

            labelList freeToGlobalAddressing(0);

            PtrList<scalarField> freeprocY(Y_.size());
            forAll(freeprocY, ns)
            {
                freeprocY.set
                (
                    ns,
                    new scalarField(0)
                );
            }

            forAll(isOccupied, kk)
            {
                reduce(isOccupied[kk], orOp<bool>());
            }

            label nFree = 0;

            forAll(isOccupied, kk)
            {
                if(!isOccupied[kk])
                {

                    nFree++;

                    freeprocHs.setSize(nFree);
                    freeprocP.setSize(nFree);
                    freeprocRho.setSize(nFree);
                    freeprocHc.setSize(nFree);
                    freeprocT.setSize(nFree);
                    freeToGlobalAddressing.setSize(nFree);

                    forAll(freeprocY, ns)
                    {
                        freeprocY[ns].setSize(nFree);
                    }


                    freeprocHs[nFree-1] = globalHs[kk];
                    freeprocP[nFree-1]  = globalP[kk];
                    freeprocRho[nFree-1]  = globalRho[kk];
                    freeprocHc[nFree-1] = globalHc[kk];
                    freeprocT[nFree-1] = globalT[kk];
                    freeToGlobalAddressing[nFree-1] = kk;
                    forAll(freeprocY, ns)
                    {
                        freeprocY[ns][nFree-1] = globalY[ns][kk];
                    }

                }
            }

            labelList nFreePlaces(Pstream::nProcs(), 0); // = rhoSize - minRhoSize;

            nFreePlaces[Pstream::myProcNo()] = rhoSize - minRhoSize;

            reduce(nFreePlaces, sumOp<labelList>());

            label freeStartIndex = 0;
            for(label kk = 1; kk <= Pstream::myProcNo(); kk++)
            {
                freeStartIndex += nFreePlaces[kk-1];
            }

            for(label kk = freeStartIndex; kk < freeStartIndex+nFreePlaces[Pstream::myProcNo()]; kk++)
            {

                label curSize = procLabels.size();

                procLabels.setSize(curSize+1);
                procLabels[curSize] = freeToGlobalAddressing[kk];

                procHs.setSize(curSize+1);
                procP.setSize(curSize+1);
                procRho.setSize(curSize+1);
                procHc.setSize(curSize+1);
                procT.setSize(curSize+1);

                forAll(procY, ns)
                {
                    procY[ns].setSize(curSize+1);
                }

                procHs[curSize] = freeprocHs[kk];
                procP[curSize] = freeprocP[kk];
                procRho[curSize] = freeprocRho[kk];
                procHc[curSize] = freeprocHc[kk];
                procT[curSize] = freeprocT[kk];

                scalar sumPhi = 0;

                forAll(globalY, ns)
                {
                    procY[ns][curSize] = freeprocY[ns][kk];
                }

            }

            TDACChemistry_.solveDefined
            (
                regionMesh().time().deltaT().value(),
                labelList(procHs.size(), 1.0),
                procHs,
                procP,
                procY,
                procRho,
                procHc,
                procT,
                procRR
            );

            for(label kk = 0; kk < rhoSize; kk++)
            {
                for(label jj = 0; jj < Y_.size(); jj++)
                {
                    label curIndex = procLabels[kk];
                    globalRR[jj][curIndex] = procRR[jj][kk];
                }
            }


            for(label ns = 0; ns < Y_.size(); ns++)
            {
                    reduce(globalRR[ns], sumOp<scalarField>());
            }

            forAll(RR_, ns)
            {
                RR_[ns].internalField() = 0.0;
                RR_[ns].correctBoundaryConditions();
            }
            Sh_.internalField() = 0.0;
            Sh_.correctBoundaryConditions();

            for(label kk = 0; kk < rhoSize; kk++)
            {
                forAll(RR_, ns)
                {
                    RR_[ns][kk] = globalRR[ns][startInGlobal+kk];
                }
            }

            forAll(RR_, ns)
            {
                RR_[ns].correctBoundaryConditions();
            }

            scalarField z(Chi_.internalField().size(), 0.0);

            forAll(z, celli)
            {
                z[celli] = regionMesh().C()[celli].x();
            }

            if(solveUpToMaxZ_)
            {
                forAll(z, celli)
                {
                    if(z[celli] > maxZ_)
                    {
                        forAll(RR_, ns)
                        {
                            RR_[ns][celli] = 0.0;
                        }
                    }
                }
            }

            forAll(z, celli)
            {
                if(z[celli] > zMaxForRR_)
                {
                    Chi()[celli] = 0.0;
                    forAll(RR_, ns)
                    {
                        RR_[ns][celli] = 0.0;
                    }
                }

                if(solveUpToMaxZ_)
                {
                    if
                    (
                        Chi()[celli] < SMALL
                    )
                    {
                        forAll(RR_, ns)
                        {
                            RR_[ns][celli] = 0.0;
                        }
                    }
                }
            }

            forAll(Y_, ns)
            {
                forAll(Sh_, cellI)
                {
                    scalar hi = gasProperties_[ns].Hc();
                    Sh_[cellI] -= hi*RR_[ns][cellI];
                }
            }

            Sh_.correctBoundaryConditions();

    //      step 2, solve diffusion problem in the entire time-step starting from the new compositions

            volScalarField T = thermo().T();
            Cp = thermo().Cp();

            // species equation

            volScalarField Yt = 0.0 * Y_[0];
            label inertIndex = -1;

            RRNO_.internalField() = 0.0;
            RRNO_.correctBoundaryConditions();
            RRNO2_.internalField() = 0.0;
            RRNO2_.correctBoundaryConditions();
            RRN2O_.internalField() = 0.0;
            RRN2O_.correctBoundaryConditions();

            forAll(RRSpecies_, i)
            {
                RRSpecies_[i].internalField() = 0.0;
                RRSpecies_[i].correctBoundaryConditions();
            }

            /*
            forAll(Y_, ns)
            {
                Info << "specie : " << Y_[ns].name() << ", RR max = " << max(RR_[ns]).value() << ", RR min = " << min(RR_[ns]).value() << endl;
            }
            */

            for (label i = 0; i < Y_.size(); i++)
            {
                if (Y_[i].name() != inertSpecie_)
                {
                    volScalarField& Yi = Y_[i];

                    volScalarField laplacianY = fvc::laplacian(Yi);

                    solve
                    (
                        fvm::ddt(Yi)
                      - fvm::laplacian(0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0), Yi)
                      + (fvc::grad(Yi) & fvc::grad(0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0)))
                        ==
                        RR_[i]/rho_
                        ,
                        primaryMesh().solver("YiRIF")
                    );

                    //Info << Y_[i].name() << "RIF, max = " << max(Yi).value() << ", min = " << min(Yi).value() << endl;

                    Yi.max(0.0);

                    Yi.correctBoundaryConditions();
                    Yt += Yi;

                    if
                    (
                        Yi.name() == "NO"
                    )
                    {
                        RRNO_ += RR_[i];
                    }

                    if
                    (
                        Yi.name() == "NO2"
                    )
                    {
                        RRNO2_ += RR_[i];
                    }

                    if
                    (
                        Yi.name() == "N2O"
                    )
                    {
                        RRN2O_ += RR_[i];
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

            Info << "flamelet, max RRNO_ = " << max(RRNO_).value() << ", min = " << min(RRNO_).value() << endl;
            Info << "flamelet, max RRNO2_ = " << max(RRNO2_).value() << ", min = " << min(RRNO2_).value() << endl;
            Info << "flamelet, max RRN2O_ = " << max(RRN2O_).value() << ", min = " << min(RRN2O_).value() << endl;

            Y_[inertIndex] = scalar(1) - Yt;

            volScalarField& hs = thermo().he();

            Pout << "For flamelet, max T = " << max(T_.internalField()) << endl;

            solve
            (
                    fvm::ddt(hs)
                  - fvm::laplacian(0.5 * Chi() * dimensionedScalar("one", dimLength*dimLength, 1.0) ,hs)
                  + (fvc::grad(hs) & fvc::grad(0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0)))
                    ==
                    Sh_/rho_ + dpdt/rho_,
                    primaryMesh().solver("TRIF")
            );

            hs.correctBoundaryConditions();
            thermo_.correct();

            rho_  = thermo_.rho();

        }

        if(primaryMesh().time().outputTime())
        {

/*
            const volScalarField& hs = thermo().he();

            volScalarField HcPv
            (
                IOobject
                (
                    "HcPv",
                    regionMesh().time().timeName(),
                    regionMesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                regionMesh(),
                dimensionedScalar("zero", dimEnergy/dimMass, 0.0),
                fixedValueFvPatchScalarField::typeName
            );

            forAll(hs, celli)
            {
                gasHThermoPhysics mixture = 0.0 * gasProperties_[0];
                forAll(Y_, ns)
                {
                    mixture += Y_[ns][celli]/gasProperties_[ns].W()*gasProperties_[ns];
                }
                HcPv[celli] = -mixture.Hc();
            }
            forAll(hs.boundaryField(), patchi)
            {
                forAll(hs.boundaryField()[patchi], facei)
                {
                    gasHThermoPhysics mixture = 0.0 * gasProperties_[0];
                    forAll(Y_, ns)
                    {
                        mixture += Y_[ns].boundaryField()[patchi][facei]/gasProperties_[ns].W()*gasProperties_[ns];
                    }
                    HcPv.boundaryField()[patchi][facei] = -mixture.Hc();
                }
            }

            HcPv.write();
*/
        }

        RIFSoot_->calculateFlamelet();

