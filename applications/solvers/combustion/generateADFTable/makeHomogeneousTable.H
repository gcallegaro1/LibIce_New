                forAll(interpolatedC, ci)
                {
                    volScalarField homT
                    (   
                        IOobject
                        (
                            "homT",
                            runTime.timeName(),
                            mesh
                        ),
                        mesh, 
                        dimensionedScalar("tempVal", dimTemperature, tInterval[it]), 
                        zeroGradientFvPatchScalarField::typeName
                    );

                    volScalarField homZ
                    (   
                        IOobject
                        (
                            "homZ",
                            runTime.timeName(),
                            mesh
                        ),
                        mesh, 
                        dimensionedScalar("mixFrac", dimless, zInterval[zi]), 
                        zeroGradientFvPatchScalarField::typeName
                    );

                    volScalarField homP
                    (   
                        IOobject
                        (
                            "homP",
                            runTime.timeName(),
                            mesh
                        ),
                        mesh, 
                        dimensionedScalar("press", dimPressure, pInterval[ip]), 
                        zeroGradientFvPatchScalarField::typeName
                    );

                    volScalarField homRho
                    (   
                        IOobject
                        (
                            "homRho",
                            runTime.timeName(),
                            mesh
                        ),
                        mesh, 
                        dimensionedScalar("dens", dimDensity, 1.0), 
                        zeroGradientFvPatchScalarField::typeName
                    );
                    
                    volScalarField homC
                    (   
                        IOobject
                        (
                            "homC",
                            runTime.timeName(),
                            mesh
                        ),
                        mesh, 
                        dimensionedScalar("progVar", dimless, interpolatedC[ci]), 
                        zeroGradientFvPatchScalarField::typeName
                    );
                    
                    volScalarField homSh
                    (   
                        IOobject
                        (
                            "homSh",
                            runTime.timeName(),
                            mesh
                        ),
                        mesh, 
                        dimensionedScalar("hrr", dimEnergy/dimMass/dimTime, 0.0), 
                        zeroGradientFvPatchScalarField::typeName
                    );
                    
                    PtrList<volScalarField> homY(Y.size());
                    forAll(homY, ns)
                    {
                        homY.set
                        (
                            ns,
                            new volScalarField
                            (
                                IOobject
                                (
                                    "hom"+Y[ns].name(),
                                    runTime.timeName(),
                                    mesh
                                ),
                                mesh, 
                                dimensionedScalar("zero", dimless, 0.0), 
                                zeroGradientFvPatchScalarField::typeName
                            )
                        );
                    }

                    PtrList<volScalarField> homYoutput(Youtput.size());
                    forAll(homYoutput, ns)
                    {
                        homYoutput.set
                        (
                            ns,
                            new volScalarField
                            (
                                IOobject
                                (
                                    "hom"+Youtput[ns].name(),
                                    runTime.timeName(),
                                    mesh
                                ),
                                mesh, 
                                dimensionedScalar("zero", dimless, 0.0), 
                                zeroGradientFvPatchScalarField::typeName
                            )
                        );
                    }
                    
                    volScalarField pvSource = fLibrary->pvSource
                    (
                        runTime.deltaTValue(),
                        homZ,
                        0.0*homZ,
                        homC,
                        0.0*homC,
                        0.0*Chi,
                        homT,
                        homP,
                        homRho,
                        homY,
                        0.0*thermo.he(),
                        homSh
                    );    


                    interpolatedSh = 0;
                    
                    fLibrary->updateComposition
                    (
                        homY,
                        homYoutput,
                        homZ,
                        0.0*homZ,
                        homC,
                        0.0*homC,
                        0.0*Chi,
                        homT,
                        homP
                    );     
                 
                    forAll(Y, ns)
                    {
                        if(Y[ns].name() == "O2")
                        {
                            interpolatedVirtualY[virtualIndexing::O2][ci] = homY[ns][0];
                        }
                        if(Y[ns].name() == "CO2")
                        {
                            interpolatedVirtualY[virtualIndexing::CO2][ci] = homY[ns][0];
                        }
                        if(Y[ns].name() == "CO")
                        {
                            interpolatedVirtualY[virtualIndexing::CO][ci] = homY[ns][0];
                        }
                        if(Y[ns].name() == "H2O")
                        {
                            interpolatedVirtualY[virtualIndexing::H2O][ci] = homY[ns][0];
                        }
                        if(Y[ns].name() == "N2")
                        {
                            interpolatedVirtualY[virtualIndexing::N2][ci] = homY[ns][0];
                        }
                        if(Y[ns].name() == "H2")
                        {
                            interpolatedVirtualY[virtualIndexing::H2][ci] = homY[ns][0];
                        }
                        if(Y[ns].name() == fuelName)
                        {
                            interpolatedVirtualY[virtualIndexing::fuel][ci] = homY[ns][0];
                        }
                    }

                    forAll(Youtput, ns)
                    {
                        interpolatedOutputY[ns][ci] = homYoutput[ns][0];
                    }
Info << "pre cMax" << endl;
                    volScalarField maxProgVar = fLibrary->cMax
                    (
                        runTime.deltaTValue(),
                        homZ,
                        0.0*homZ,
                        homC,
                        0.0*homC,
                        0.0*Chi,
                        homT,
                        homP,
                        homSh
                    );                                           
Info << "pre c0" << endl;
                    volScalarField minProgVar = fLibrary->c0
                    (
                        runTime.deltaTValue(),
                        homZ,
                        0.0*homZ,
                        homC,
                        0.0*homC,
                        0.0*Chi,
                        homT,
                        homP,
                        homSh
                    );         
  Info << "pre minPV" << endl;                  
                    minPV = minProgVar[0];
                    Info << "pre maxPV" << endl; 
                    maxPV = maxProgVar[0];   
                    Info << "pre interpolate" << endl; 
                    interpolatedCdot[ci] = pvSource[0]/max(SMALL,(maxPV - minPV));
                    Info << "post interpolate" << endl; 
                                                      
                }
