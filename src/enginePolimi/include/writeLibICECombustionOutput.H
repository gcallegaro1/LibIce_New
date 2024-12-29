#ifdef _sparkIgnitionModel
    
    //- Define and update pAvg and totCylinderMass
    
    scalar pAvg = p.weightedAverage(mesh.V()).value();
    scalar totCylinderMass = fvc::domainIntegrate(rho).value();
    
    
    //- Define and update tAverage
    
    scalar tAverage = 0;

    {
        scalar totEnthalpy = fvc::domainIntegrate(rho*h).value();
        scalarField massY(Y.size(), 0);
        forAll(massY, i)
        {
            massY[i] = fvc::domainIntegrate(rho*Y[i]).value();
        }
        massY /= totCylinderMass;

        gasHThermoPhysics mixture = 0.0 * gasProperties[0];
        forAll(massY, i)
        {
            //mixture += massY[i] / gasProperties[i].W() * gasProperties[i];
            mixture += massY[i] * gasProperties[i];
        }

        tAverage = mixture.THa(totEnthalpy/totCylinderMass, pAvg, 1000.0);

    }
    
    
    
    //- Define and update mass1
    
    scalarField mass1(Y.size(), 0.0);

    forAll(mass1, ns)
    {
        mass1[ns] =
                        fvc::domainIntegrate(rho*Y[ns]).value()
                        #ifdef _withSpray
                        -
                        fvc::domainIntegrate
                        (
                            parcels.Srho(ns)
                        ).value()*runTime.deltaTValue()
                        #endif
                        ;
    }
    
    
    
    //- Define and update rohrRif
    
    scalar rohrRif = 0.0;

    forAll(mass0, ns)
    {
        rohrRif +=  (mass0[ns] - mass1[ns])*gasProperties[ns].Hf()/runTime.deltaTValue();
    }

    rohrRif *= nSectors;
    
#endif


#ifdef _isEngineSolver

    if(!firstTimeStep)
    {
        scalar gamma0 = 0;
        scalar gamma1 = 0;
        scalar totMass0 = sum(mass0);
        scalar totMass1 = sum(mass1);

        gasHThermoPhysics mixture0 = 0.0 * gasProperties[0];
        gasHThermoPhysics mixture1 = 0.0 * gasProperties[0];

        forAll(mass0, kk)
        {
            mixture0 += mass0[kk]/totMass0 * gasProperties[kk];
            mixture1 += mass1[kk]/totMass1 * gasProperties[kk];
        }

        scalar cp0 = mixture0.Cp(pAvg, tAverage);
        scalar cp1 = mixture1.Cp(pAvg, tAverage);

        scalar cv0 = mixture0.Cv(pAvg, tAverage);
        scalar cv1 = mixture1.Cv(pAvg, tAverage);

        scalar cpMean = 0.5 * (cp0 + cp1);
        scalar cvMean = 0.5 * (cv0 + cv1);

        scalar kMean = cpMean/cvMean;

        scalar dpdTheta = (pAvg-pAvOld)/runTime.deltaTheta();
        scalar dVdTheta = (gSum(mesh.V()) - gSum(mesh.V0()))/runTime.deltaTheta();

        scalar pAverage = 0.5*(pAverage+pAvOld);
        scalar vAverage = 0.5*(gSum(mesh.V()) + gSum(mesh.V0()));

        scalar ahrr1 = kMean/(kMean-1.0) * pAverage * dVdTheta + 1.0 / (kMean-1.0) * vAverage * dpdTheta;
        ahrr1 *= scalar(nSectors);
        scalar ahrr2 = rohrRif  * nSectors + sum(surfHeat) * nSectors;

        scalar eTot1 = 0.0;

        forAll(rho, celli)
        {
            gasHThermoPhysics mixture = 0.0 * gasProperties[0];

            forAll(Y, kk)
            {
                mixture += Y[kk][celli] * gasProperties[kk];
            }
            eTot1 += rho[celli]*mesh.V()[celli]*mixture.Es(p[celli], T[celli]);
        }
        reduce(eTot1, sumOp<scalar>());

        scalar ahrr3 = (eTot1 - eTot0)/runTime.deltaTheta()  * nSectors + pAverage * dVdTheta  * nSectors;
        //scalar ahrr4 = ahrr3 - fvc::domainIntegrate(parcels.STotEnthalpy()).value() * nSectors / (runTime.rpm().value()*6.0);
        scalar ahrr4 = ahrr3;
        #ifdef _withSpray
            ahrr4 -= fvc::domainIntegrate(parcels.STotEnthalpy()).value() * nSectors / (runTime.rpm().value()*6.0);
        #endif

        if(Pstream::master() || !Pstream::parRun())
        {
            gammaCyl << runTime.timeName() << "\t" << kMean << endl;
            cylAhrr << runTime.timeName() << "\t" << ahrr1 << "\t" << ahrr2 << "\t" << ahrr3 << "\t" << ahrr4 << endl;
        }

    }

#endif

p1Work = p.weightedAverage(mesh.V()).value();
v1Work = gSum(mesh.V())*nSectors;

{

    scalar dV = v1Work - v0Work;
    scalar dp = p1Work - p0Work;
    scalar pdV = 0.5 * (p0Work + p1Work) * dV;
    scalar Vdp = 0.5 * (v0Work + v1Work) * dp;

    scalar gammaAhrr = 1.4 - 0.2*::exp(-1.0e3/tAverage);
    curWork += pdV;
    curAhrrWork=(gammaAhrr*pdV+Vdp)/(gammaAhrr-1.0)/runTime.deltaTValue();
    cumAhrrWork += curAhrrWork*runTime.deltaTValue();
    
    scalar totCylMoles = 0.0;
    
    forAll(Y, i)
    {
        totCylMoles += fvc::domainIntegrate(rho*Y[i]).value()/gasProperties[i].W();
    }
    
    scalar cylW = fvc::domainIntegrate(rho).value() / totCylMoles  ;
    


    if(Pstream::master() || !Pstream::parRun())
    {
        #ifdef _isEngineSolver
            cylWork << runTime.timeName() << "\t" << curWork << "\t" << curAhrrWork << "\t" <<  curAhrrWork/(runTime.rpm().value()*6.0) << "\t" << cumAhrrWork << "\t" << cylW << endl;
        #else
            cylWork << runTime.timeName() << "\t" << curWork << "\t" << curAhrrWork << "\t" <<  0 << "\t" << cumAhrrWork << "\t" << cylW << endl;
        #endif
    }
}

