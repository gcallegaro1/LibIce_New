        {
            Info << "Solving mixing" << endl;

            volScalarField T = thermo().T();
	        volScalarField Cp = thermo().Cp();

            // species equation

            volScalarField Yt = 0.0 * Y_[0];
            label inertIndex = -1;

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
                      ,
                      primaryMesh().solver("YiRIF")
                    );

                    Yi.max(0.0);
                    Yi.correctBoundaryConditions();

                    Yt += Yi;
                }
                else
                {
                    inertIndex = i;
                }
            }

            Y_[inertIndex] = scalar(1) - Yt;

    	    volScalarField& hs = thermo().hs();

            solve
            (
                    fvm::ddt(hs)
                  - fvm::laplacian(0.5 * Chi() * dimensionedScalar("one", dimLength*dimLength, 1.0) ,hs)
                  + (fvc::grad(hs) & fvc::grad(0.5 * Chi()*dimensionedScalar("one", dimLength*dimLength, 1.0)))
              , primaryMesh().solver("TRIF")
            );

	        hs.correctBoundaryConditions();
            thermo_.correct();    
	                
            rho_  = thermo_.rho();

            Info << "Step 2, end: min T = " << min(T_.internalField()) << ", max T = " << max(T_.internalField()) << endl;
        }


