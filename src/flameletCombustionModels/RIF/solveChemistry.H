        {

            //step 1, solve chemistry for half of the time step

            pChemistry_->solve(time, chemTime.value()); 

            volScalarField Yt = 0.0 * Y_[0];
            label inertIndex = -1;

            for (label i = 0; i < Y_.size(); i++)
            {
                if (Y_[i].name() != inertSpecie_)
                {
                    volScalarField& Yi = Y_[i];
                    volScalarField oldYi = Y_[i];

                    Yi = oldYi + pChemistry()().RR(i)/rho_ * chemTime; 

                    Yi.storePrevIter();

                    Yi.max(0.0);

                    Yt += Yi;
                    Yi.correctBoundaryConditions();
                    Yi.oldTime() = Yi;
                }
                else
                {
                    inertIndex = i;
                }
            }

            Y_[inertIndex] = scalar(1) - Yt;
            Y_[inertIndex].max(0.0);
            Y_[inertIndex].correctBoundaryConditions();

            Y_[inertIndex].oldTime() = Y_[inertIndex];

            Info << "species SOLVED" << endl;

            // solve enthalpy equation

            DimensionedField<scalar, volMesh> chemistrySh
            (
                IOobject
                (
                    "flamelet::chemistry::Sh",
                    T().time().timeName(),
                    T().mesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                T().mesh(),
                dimensionedScalar("chemistrySh", dimEnergy/dimTime/dimVolume, 0.0)
            );

            chemistrySh = pChemistry()().Sh()();

            volScalarField& hs = thermo().hs();
            volScalarField hsOld = hs;

            hs = hsOld + chemTime * (pChemistry()().Sh()() + dpdt)/rho_; 

            hs.correctBoundaryConditions();

            hs.oldTime() = hs;

            thermo().correct();

            rho_ = thermo().rho();


        }


