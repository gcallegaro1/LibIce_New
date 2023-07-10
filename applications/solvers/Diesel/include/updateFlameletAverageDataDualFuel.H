        forAll(mass0, ns)
        {
            mass0[ns] = (fvc::domainIntegrate(rho*Y[ns])).value();
        }
        
        massRho0 = fvc::domainIntegrate(rho).value();
        massRhoZ0 = fvc::domainIntegrate(rho*(ZFuel1+ZFuel2)).value(); //GGG
        
        eTot0 = 0.0;

        forAll(rho, celli)
        {
            gasHThermoPhysics mixture = 0.0 * gasProperties[0];

            forAll(Y, kk)
            {
                mixture += Y[kk][celli] * gasProperties[kk];
            }
            eTot0 += rho[celli]*mesh.V()[celli]*mixture.Es(p[celli], T[celli]);
        }
        reduce(eTot0, sumOp<scalar>());

        #ifdef _flameletCombustionModel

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
