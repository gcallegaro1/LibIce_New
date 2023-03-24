
#ifdef _localheatTransfer

    //Info << "local heat transfer" << endl;

    if(writeHeatTransferFiles)
    {
        #ifdef _isEngineSolver
            word curTimeN = "Crank";
            scalar curTimeVal = runTime.theta();
            scalar curDeltaTimeVal = runTime.deltaTheta();
        #else
            word curTimeN = "Time";
            scalar curTimeVal = runTime.value();
            scalar curDeltaTimeVal = runTime.deltaTValue();
        #endif

        //Info << "writeHeatTransferFiles" << endl;

        bool writeHeatTransferNow = false;

        if(writeHeatTransferEveryTimeStep)
        {
            writeHeatTransferNow = true;
        }
        else
        {

            forAll (timeStepValuesForHeatTransfer, i)
            {
                if
                (
                    mag(timeStepValuesForHeatTransfer[i] - curTimeVal)
                    < 0.5*curDeltaTimeVal
                )
                {

                    Info<< "Writing heat transfer data " << timeStepValuesForHeatTransfer[i]
                            << runTime.unit() << endl;

                    writeHeatTransferNow = true;
                    break;
                }
            }

        }

        //Info << "write now 0" << endl;

        scalarField avgU(nWallPatches, 0);
        scalarField avgTKE(nWallPatches, 0);
        scalarField avgEps(nWallPatches, 0);
        scalarField avgNearWallT(nWallPatches, 0);
        scalarField avgWallT(nWallPatches, 0);
        scalarField avgPress(nWallPatches, 0);
        scalarField avgHTC(nWallPatches, 0);
        scalarField wallArea(nWallPatches, 0);
        scalarField totHT(cumHT);
        scalarField avgYPlus(nWallPatches,0);

        if(writeHeatTransferNow)
        {

            //Info << "write now 1" << endl;

            typedef nutWallFunctionFvPatchScalarField
                wallFunctionPatchField;

            const volScalarField& k = turbulence->k()();
            const volScalarField& epsilon = turbulence->epsilon()();
            const volScalarField& nut = turbulence->nut()();

            //Info << "write now 2" << endl;

            scalarField ht1(nWallPatches, 0);

            {

                #ifdef _nonReacting

                volScalarField& he = thermo.he();        
                surfaceScalarField heatFlux =
                    fvc::interpolate(thermophysicalTransport->alphaEff())*fvc::snGrad(he);

                #else

                surfaceScalarField heatFlux =
                    fvc::interpolate(thermophysicalTransport->alphaEff())*fvc::snGrad(hs);


                #endif

                const surfaceScalarField::Boundary& patchHeatFlux =
                    heatFlux.boundaryField();

                label curPatch = 0;

                forAll(patchHeatFlux, patchi)
                {
                    if (typeid(mesh.boundary()[patchi]) == typeid(wallFvPatch))
                    {

                        ht1[curPatch] =
                        sum
                        (
                            mesh.magSf().boundaryField()[patchi]
                            *
                            patchHeatFlux[patchi]
                        );

                        curPatch++;
                    }
                }

                //Info << "write now 3" << endl;

                forAll(surfHeat, kk)
                {
                    reduce(ht1[kk], sumOp<scalar>());
                }

                forAll(ht1, patchi)
                {
                    cumHT[patchi] += 0.5 * runTime.deltaTValue() * (ht1[patchi] + ht0[patchi]);
                }


                //Info << "write now 4" << endl;

                for(label i = 0; i < nWallPatches; i++)
                {

                    label curWallPatch = patchIndexesForHeatTransfer[i];
                    //Info << "curWallPatch = " << curWallPatch << endl;

                    vectorField Uw = U.boundaryField()[curWallPatch].patchInternalField()();
                    //Info << "Uw" << endl;
                    scalarField Tw = T.boundaryField()[curWallPatch].patchInternalField()();
                    //Info << "Tw" << endl;

                    const wallFunctionPatchField& nutPw =
                        dynamic_cast<const wallFunctionPatchField&>
                            (nut.boundaryField()[curWallPatch]);

                    //Info << "cast" << endl;

                    scalarField yp = nutPw.yPlus();

                    //Info << "yp" << endl;

                    forAll(mesh.boundary()[curWallPatch], facei)
                    {

                        const scalar sf = mesh.magSf().boundaryField()[curWallPatch][facei];

                        avgU[i] += mag(Uw[facei])*sf;

                        avgTKE[i] += k.boundaryField()[curWallPatch][facei]*sf;

                        //avgEps[i] += epsilon.boundaryField()[curWallPatch][facei]*sf;

                        avgNearWallT[i] += Tw[facei]*sf;

                        avgWallT[i] += T.boundaryField()[curWallPatch][facei]*sf;

                        avgPress[i] += p.boundaryField()[curWallPatch][facei]*sf;

                        scalar htc = 
                                        patchHeatFlux[curWallPatch][facei]
                                        /
                                        (
                                            (T.boundaryField()[curWallPatch][facei] - Tw[facei]) 
                                            + 
                                            SMALL
                                        );
                                        
                        avgHTC[i] += mag(htc)*sf;

                        wallArea[i] += sf;
                        avgYPlus[i] += sf*yp[facei];

                    }

                }

                //Info << "write now 5" << endl;

            }

            reduce(wallArea, sumOp<scalarField>());
            wallArea += SMALL;

            reduce(avgU, sumOp<scalarField>());
            reduce(avgTKE, sumOp<scalarField>());
            reduce(avgEps, sumOp<scalarField>());
            reduce(avgNearWallT, sumOp<scalarField>());
            reduce(avgWallT, sumOp<scalarField>());
            reduce(avgPress, sumOp<scalarField>());
            reduce(avgHTC, sumOp<scalarField>());
            reduce(avgYPlus, sumOp<scalarField>());

            avgU /= wallArea;
            avgTKE /= wallArea;
            avgEps /= wallArea;
            avgNearWallT /= wallArea;
            avgWallT /= wallArea;
            avgPress /= wallArea;
            avgHTC /= wallArea;
            avgYPlus /= wallArea;

            forAll(avgU, patchi)
            {

                *avgHTFile[patchi] << curTimeVal << "\t"
                    << avgU[patchi] << "\t"
                    << avgTKE[patchi] << "\t"
                    << avgEps[patchi] << "\t"
                    << avgNearWallT[patchi] << "\t"
                    << avgWallT[patchi] << "\t"
                    << avgPress[patchi] << "\t"
                    << avgHTC[patchi] << "\t"
                    << ht1[patchi] << "\t"
                    << wallArea[patchi] << "\t"
                    << totHT[patchi] << "\t"
                    << avgYPlus[patchi] << endl;

            }
        }

        if(writeHeatTransferTimeInterval > SMALL && writeHeatTransferNow)
        {

            OFstream pointPatchHTW(path/"heatTransfer"/"pointPatchHTW"+extension+"."+Foam::name(curTimeVal));

            const volSymmTensorField Reff(turbulence->devTau());

            scalar TMean = T.weightedAverage(mesh.V()).value();
            scalar pMean = p.weightedAverage(mesh.V()).value();

            if(Pstream::master())
            {
                pointPatchHTW << curTimeN << "\t" << curTimeVal << "\t" << "(" << runTime.unit() << " )" << endl;
                pointPatchHTW << "Ave Gas Temperature" << "\t" << TMean << "\t" << "(K)" << endl;
                pointPatchHTW << "Ave Gas Pressure" << "\t" << pMean/1e6 << "\t" << "(MPa)" << endl;
                pointPatchHTW << "Total Wall Surface Area" << "\t" << sum(wallArea) << "\t" << "(m^2)" << endl;
                pointPatchHTW << "Surface Ave Heat Flux" << "\t" << sum(totHT)/sum(wallArea) << "\t" << "(W/m^2)" << endl;
                pointPatchHTW << "Surface Ave HTC" << "\t" << sum(avgHTC)/nWallPatches << "\t" << "(W/m^2/K)" << endl;
                pointPatchHTW << nl;
            }

    //        PtrList<scalarField> htwPatchData(0);

            label curProc = Pstream::myProcNo();

            List<List<scalarField> > htwPatchData; //(Pstream::nProcs);
            htwPatchData.setSize(Pstream::nProcs());
            htwPatchData[curProc].setSize(0);

            label nPatchPoints = 0;

            #ifdef _nonReacting

            volScalarField& he = thermo.he();        
            surfaceScalarField heatFlux =
                fvc::interpolate(thermophysicalTransport->alphaEff())*fvc::snGrad(he);

            #else

            surfaceScalarField heatFlux =
                fvc::interpolate(thermophysicalTransport->alphaEff())*fvc::snGrad(hs);


            #endif

            const surfaceScalarField::Boundary& patchHeatFlux =
                heatFlux.boundaryField();

            forAll(mesh.boundary(), patchi)
            {
                if (typeid(mesh.boundary()[patchi]) == typeid(wallFvPatch))
                {

                    scalarField Tcell = T.boundaryField()[patchi].patchInternalField();
                    scalarField Twall = T.boundaryField()[patchi];
                    scalarField deltaTemp  = Tcell-Twall;

                    vectorField Ucell = U.boundaryField()[patchi].patchInternalField();
                    vectorField wallShearStress = (-mesh.Sf().boundaryField()[patchi]/mesh.magSf().boundaryField()[patchi]) & Reff.boundaryField()[patchi];

                    forAll(mesh.boundary()[patchi], facei)
                    {

                        label curProc = Pstream::myProcNo();

                        const vector& fc = mesh.boundary()[patchi].Cf()[facei];
                        const scalar& Sf = mesh.magSf().boundaryField()[patchi][facei];


                        htwPatchData[curProc].setSize(nPatchPoints+1);

                        htwPatchData[curProc][nPatchPoints] = scalarField(patchHeatTransferOutputOrder::END_, 0);

                        htwPatchData[curProc][nPatchPoints][patchHeatTransferOutputOrder::patchID] = patchi;
                        htwPatchData[curProc][nPatchPoints][patchHeatTransferOutputOrder::cx] = fc.x();
                        htwPatchData[curProc][nPatchPoints][patchHeatTransferOutputOrder::cy] = fc.y();
                        htwPatchData[curProc][nPatchPoints][patchHeatTransferOutputOrder::cz] = fc.z();
                        htwPatchData[curProc][nPatchPoints][patchHeatTransferOutputOrder::tCell] = Tcell[facei];
                        htwPatchData[curProc][nPatchPoints][patchHeatTransferOutputOrder::heatFlux] = patchHeatFlux[patchi][facei];
                        htwPatchData[curProc][nPatchPoints][patchHeatTransferOutputOrder::faceArea] = Sf;
                        htwPatchData[curProc][nPatchPoints][patchHeatTransferOutputOrder::tWall] = T.boundaryField()[patchi][facei];

                        //htwPatchData[curProc][nPatchPoints][patchHeatTransferOutputOrder::htc] = patchHeatFlux[patchi][facei]/(Sf * max(SMALL, mag(deltaTemp[facei])));
                        htwPatchData[curProc][nPatchPoints][patchHeatTransferOutputOrder::htc] = patchHeatFlux[patchi][facei]/(max(SMALL, mag(deltaTemp[facei])));

                        htwPatchData[curProc][nPatchPoints][patchHeatTransferOutputOrder::cx0] = fc.x();
                        htwPatchData[curProc][nPatchPoints][patchHeatTransferOutputOrder::cy0] = fc.y();
                        htwPatchData[curProc][nPatchPoints][patchHeatTransferOutputOrder::cz0] = fc.z();
                        htwPatchData[curProc][nPatchPoints][patchHeatTransferOutputOrder::heatFluxConv] = patchHeatFlux[patchi][facei];
                        htwPatchData[curProc][nPatchPoints][patchHeatTransferOutputOrder::htcConv] = htwPatchData[curProc][nPatchPoints][patchHeatTransferOutputOrder::htc];
                        htwPatchData[curProc][nPatchPoints][patchHeatTransferOutputOrder::magU] = mag(Ucell[facei]);

                        htwPatchData[curProc][nPatchPoints][patchHeatTransferOutputOrder::wallStress] = mag(wallShearStress[facei]);

                        nPatchPoints++;
                    }
                }
            }

            Pstream::gatherList(htwPatchData);

            if(Pstream::master())
            {
                forAll(htwPatchData, proci)
                {
                    forAll(htwPatchData[proci], pointi)
                    {
                        forAll(htwPatchData[proci][pointi], datai)
                        {
                            pointPatchHTW << htwPatchData[proci][pointi][datai] << "\t";
                        }
                        pointPatchHTW << endl;
                    }
                }

                pointPatchHTW << endl;

            }

        }
    }

#endif
