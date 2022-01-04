        scalarField mass0(Y.size(), 0.0);

        forAll(mass0, ns)
        {
            mass0[ns] = (fvc::domainIntegrate(rho*Y[ns])).value();
        }

        #ifdef _flameletCombustionModel

        PtrList<scalarField> mass0InFlamelets(nFlamelets);
        forAll(mass0InFlamelets, mi)
        {
            mass0InFlamelets.set
            (
                mi,
                new scalarField(Y.size(), 0.0)
            );
        }

        if(!firstTimeStep)
        {
            forAll(mass0InFlamelets, mi)
            {
                forAll(mass0InFlamelets[mi], ns)
                {
                    mass0InFlamelets[mi][ns] = (fvc::domainIntegrate(rho*Y[ns]*If[mi])).value();
                }
            }
        }
        
        #endif
