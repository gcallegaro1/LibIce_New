    scalar gasMass0 = fvc::domainIntegrate(rho).value();

    if (twoDSpray)
    {
        gasMass0 *= constant::mathematical::twoPi/angleOfWedge;
    }

    scalar totMassInjected = 0;

    forAll(parcels.injectors(), inji)
    {
        totMassInjected += parcels.injectors()[inji].massInjected();
    }

    gasMass0 -=
        totMassInjected - parcels.massInSystem();

    scalar totMass0 = fvc::domainIntegrate(rho).value();

    scalarField mass0(Y.size(), 0.0);

    forAll(mass0, ns)
    {
        mass0[ns] = (fvc::domainIntegrate(rho*Y[ns])).value();
    }

    scalar massRho0 = fvc::domainIntegrate(rho).value();
    scalar massRhoZ0 = fvc::domainIntegrate(rho*Z).value();

    scalar pAvOld = p.weightedAverage(mesh.V()).value();

    scalar eTot0 = 0.0;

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


    bool firstTimeStep = true;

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
    
    scalar p0Work = p.weightedAverage(mesh.V()).value();
    scalar p1Work = p0Work;
    
    scalar v0Work = gSum(mesh.V())*nSectors;
    scalar v1Work = v0Work;
