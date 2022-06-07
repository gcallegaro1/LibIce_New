const ignitionSite& ignSite = ign.sites()[0]; //<--- KEEP

scalar tAfterSpark = runTime.value() - ignSite.time(); //<--- KEEP


scalar pAverage = p.weightedAverage(mesh.V()).value(); //<--- KEEP
scalar totCylinderMass = fvc::domainIntegrate(rho).value(); //<--- KEEP
scalar tAverage = 0; //<--- KEEP
scalar tuAverage = 0; //<--- KEEP

p1Work = pAverage; //ADDED to writeLibICECombustionOutput.H
v1Work = gSum(mesh.V())*nSectors; //ADDED to writeLibICECombustionOutput.H

//---> KEEP
{
    scalar totEnthalpy = fvc::domainIntegrate(rho*h).value();
    scalarField massY(Y.size(), 0);
    forAll(massY, i)
    {
        massY[i] = fvc::domainIntegrate(rho*Y[i]).value();
    }
    massY /= totCylinderMass;

    gasMixtureProperties mixture = 0.0 * gasProperties[0];
    forAll(massY, i)
    {
        mixture += massY[i] * gasProperties[i];
    }

    tAverage = mixture.THa(totEnthalpy/totCylinderMass, pAverage, 1000.0);

}
//<--- KEEP

Tav << runTime.theta() << "\t" << tAverage << endl; //<--- KEEP

//-----> ALREADY in writeLibICECombustionOutput.H
{

    scalar dV = v1Work - v0Work;
    scalar dp = p1Work - p0Work;
    scalar pdV = 0.5 * (p0Work + p1Work) * dV;
    scalar Vdp = 0.5 * (v0Work + v1Work) * dp;

    scalar gammaAhrr = 1.4 - 0.2*::exp(-1.0e3/tAverage);
    curWork += pdV;
    curAhrrWork=(gammaAhrr*pdV+Vdp)/(gammaAhrr-1.0)/runTime.deltaTValue();
    cumAhrrWork += curAhrrWork*runTime.deltaTValue();

    cylWork << runTime.theta() << "\t" << curWork << "\t" << curAhrrWork << "\t" <<  curAhrrWork/(runTime.rpm().value()*6.0) << "\t" << cumAhrrWork << endl;

}
//<----- ALREADY in writeLibICECombustionOutput.H
//---> KEEP
{
    scalar totUEnthalpy = fvc::domainIntegrate(rho*hu).value();
    scalarField massY(Y.size(), 0);
    forAll(massY, i)
    {
        massY[i] = fvc::domainIntegrate(rho*Ytracers[i]).value();
    }
    massY /= totCylinderMass;

    gasMixtureProperties mixture = 0.0 * gasProperties[0];
    forAll(massY, i)
    {
        mixture += massY[i] * gasProperties[i];
    }

    tuAverage = mixture.THa(totUEnthalpy/totCylinderMass, pAverage, 1000.0);

}
//<--- KEEP


Pav << runTime.theta() << "\t" << p.weightedAverage(mesh.V()).value() << endl; //<--- KEEP
Tuav << runTime.theta() << "\t" << tuAverage << endl;   //<--- KEEP
kav << runTime.theta() << "\t" << (turbulence->k())().weightedAverage(mesh.V()).value() << endl;    //<--- KEEP
epsav << runTime.theta() << "\t" << (turbulence->epsilon())().weightedAverage(mesh.V()).value() << endl;    //<--- KEEP
uprimeav << runTime.theta() << "\t" << ::sqrt(2.0/3.0*(turbulence->k())().weightedAverage(mesh.V()).value()) << endl; //<--- KEEP

//REMOVE ------->
Info << "Max T = " << max(T) << " K" << endl;
Info << "Min T = " << min(T) << " K" << endl;
Info << "Max p = " << max(p)/1.0e5 << " bar" << endl;
//<-------REMOVE


scalar cylMass = fvc::domainIntegrate(rho).value();     //ALREADY in writeBasicLibICEOutput.H - Is it necessary??
massBal << runTime.theta() << "\t" << cylMass*nSectors << endl;     //ALREADY in writeBasicLibICEOutput.H as massBalOut
volume << runTime.theta() << "\t" << sum(mesh.V()).value()*nSectors << endl; //ALREADY in writeBasicLibICEOutput.H as cylVolOut

debugT << nl << "Crank angle: " << runTime.theta() << endl; //<--- KEEP
debugT << "Max T = " << max(T) << " K" << endl; //<--- KEEP
debugT << "Min T = " << min(T) << " K" << endl;//<--- KEEP

engineCoN <<  runTime.theta() << "\t" << CoNum << endl; //ALREADY in writeBasicLibICEOutput.H

//-----> ALREADY in writeLibICEFlameletCombustionOutput.H
scalarField mass1(Y.size(), 0.0);

forAll(mass1, ns)
{
    mass1[ns] = (fvc::domainIntegrate(rho*Y[ns]).value()) - fvc::domainIntegrate(dieselSpray.evaporationSource(ns)).value()*runTime.deltaTValue();
}


scalar rohrTab = 0.0;

forAll(mass0, ns)
{
    rohrTab +=  (mass0[ns] - mass1[ns])*gasProperties[ns].Hc()/runTime.deltaTValue();
    Info << "Specie = " << Y[ns].name() << ", mass0 = " << mass0[ns] << ", mass1 = " << mass1[ns] << endl;

}

rohrTab /= (runTime.rpm().value()*6.0);

globRoHR += rohrTab*nSectors*runTime.deltaTheta();

cumRoHR << runTime.timeName() << "\t"<<  globRoHR
                            << "\t" << globRoHR/(dieselSpray.injectedMass(runTime.value())*nSectors + SMALL)
                            << "\t" << globRoHR/(fvc::domainIntegrate(rho*Z).value()*nSectors  + SMALL)
                            << "\t" << tAfterSpark
                            << endl;


RoHR << runTime.theta() << "\t" << rohrTab*nSectors << "\t" << tAfterSpark << "\t" <<   rohrTab*nSectors*(runTime.rpm().value()*6.0) << endl;
//<----- ALREADY in writeLibICEFlameletCombustionOutput.H

//-----> ALREADY in writeLibICEFlameletCombustionOutput.H
scalar totMol = 0.0;

forAll(Y, kk)
{
    totMol += fvc::domainIntegrate(rho*Y[kk]).value()/gasProperties[kk].W();
}
//<----- ALREADY in writeLibICEFlameletCombustionOutput.H

//-----> ALREADY in writeLibICEFlameletCombustionOutput.H
if(mesh.foundObject<volScalarField>("soot"))
{
    const volScalarField& soot =
    const_cast<volScalarField&>
    (
        mesh.lookupObject<volScalarField>("soot")
    );

    sootMass << runTime.theta() << "\t" << fvc::domainIntegrate(rho*soot).value() * nSectors << endl;
    sootAv << runTime.timeName() << "\t" << fvc::domainIntegrate(rho*soot).value()/gSum(mesh.V()) << endl;

}

scalar totCylMolesDry = 0.0;
scalar totCylMoles = 0.0;

forAll(Y, ns)
{
    totCylMoles += fvc::domainIntegrate(rho*Y[ns]/gasProperties[ns].W()).value();
    if(Y[ns].name() != "H2O")
    {
         totCylMolesDry += fvc::domainIntegrate(rho*Y[ns]/gasProperties[ns].W()).value();
    }
}

forAll(speciesMass, kk)
{
    *speciesMass[kk] << runTime.theta() << "\t" << fvc::domainIntegrate(rho*Youtput[kk]).value()/cylMass << endl;
    *speciesMol[kk] << runTime.theta() << "\t" << fvc::domainIntegrate(rho*Youtput[kk]).value()/(flamelets->outputSpeciesW()[kk])/totCylMoles << endl;
    *speciesMolDry[kk] << runTime.theta() << "\t" << fvc::domainIntegrate(rho*Youtput[kk]).value()/(flamelets->outputSpeciesW()[kk])/totCylMolesDry << endl;
}
//<----- ALREADY in writeLibICEFlameletCombustionOutput.H

//ALREADY in writeLibICEFlameletCombustionOutput.H -------->
scalar ppmNO = fvc::domainIntegrate(rho*YNOPollutant/NOPoll.W()).value()*1e6;
scalar ppmNOLib = fvc::domainIntegrate(rho*NOx/NOPoll.W()).value()*1e6;
scalar ppmNOMix = fvc::domainIntegrate(rho*NOxMix/NOPoll.W()).value()*1e6;

pollNO << runTime.theta() << "\t" << ppmNO/totCylMolesDry << endl;
pollNOLib << runTime.theta() << "\t" << ppmNOLib/totCylMolesDry << endl;
pollNOWet << runTime.theta() << "\t" << ppmNO/totCylMoles << endl;
pollNOWetLib << runTime.theta() << "\t" << ppmNOLib/totCylMoles << endl;
pollNOMix << runTime.theta() << "\t" << ppmNOMix/totCylMolesDry << endl;
pollNOWetMix << runTime.theta() << "\t" << ppmNOMix/totCylMoles << endl;
//<-------> ALREADY in writeLibICEFlameletCombustionOutput.H

NOxRRAv << runTime.theta()  << "\t" << globalThermNOxLib << "\t" << globalThermNOxRR << "\t" << globalThermNOxDestr << endl; //<--- KEEP
//NOxMass << runTime.timeName() << "\t" << fvc::domainIntegrate(rho*NOx).value() << "\t" << fvc::domainIntegrate(rho*YNOPollutant).value() << endl; //<--- NEW - VERIFY!!


scalar bMass = fvc::domainIntegrate(rho*normalizedC).value(); //<--- KEEP

burntMass << runTime.theta() << "\t" << bMass*nSectors << "\t" << tAfterSpark << endl; //<--- KEEP
fracBurnt << runTime.theta() << "\t" << bMass/cylMass << "\t" << tAfterSpark << endl; //<--- KEEP

//KEEP ---->
forAll(speciesTotMassOut, kk)
{
    *speciesTotMassOut[kk] << runTime.timeName() << "\t" << fvc::domainIntegrate(rho*Y[kk]).value() << endl;
}
//<--- KEEP


//-----> ALREADY in writeLibICEFlameletCombustionOutput.H
scalar totMassCurr = fvc::domainIntegrate(rho).value();

scalar massRho1 = fvc::domainIntegrate(rho).value();
scalar massRhoZ1 = fvc::domainIntegrate(rho*Z).value();

deltaMass << runTime.timeName() << "\t" << totMassCurr - totMass0 << "\t" << (massRho1-massRho0) << endl;

//totFuel <<  runTime.theta() << "\t" << fvc::domainIntegrate(rho*Z).value() << "\t" << (massRhoZ1-massRhoZ0) << endl;
scalar totFuelMass = fvc::domainIntegrate(rho*Z).value();
totFuel <<  runTime.theta() << "\t" << totFuelMass
                            << "\t" << totFuelMass/(max(totMassCurr - totMass0, SMALL))
                            << "\t" << (dieselSpray.injectedMass(runTime.value()))/(max(totMassCurr - totMass0, SMALL))
                            << "\t" << (dieselSpray.injectedMass(runTime.value()))/(max(totFuelMass, SMALL))
                            << endl;




scalar maxCValue = max(normalizedC).value();
scalar maxYIValue = max(YI).value();
scalar ZAtMaxC = 0;
scalar ZAtMaxYI = 0;
forAll(normalizedC, celli)
{
    if(normalizedC[celli] == maxCValue)
    {
        ZAtMaxC = Z[celli];
    }
    if(YI[celli] == maxYIValue)
    {
        ZAtMaxYI = Z[celli];
    }

}
reduce(ZAtMaxC, maxOp<scalar>());
reduce(ZAtMaxYI, maxOp<scalar>());




cMaxOut << runTime.timeName() << "\t" << max(normalizedC).value() << "\t" << max(c).value() << "\t" << ZAtMaxC << endl;
//<----- ALREADY in writeLibICEFlameletCombustionOutput.H


//-----> ALREADY in writeLibICECombustionOutput.H
if(!firstTimeStep)
{
    scalar gamma0 = 0;
    scalar gamma1 = 0;
    scalar totMass0 = sum(mass0);
    scalar totMass1 = sum(mass1);

    gasMixtureProperties mixture0 = 0.0 * gasProperties[0];
    gasMixtureProperties mixture1 = 0.0 * gasProperties[0];

    forAll(mass0, kk)
    {
        mixture0 += mass0[kk]/totMass0 / gasProperties[kk].W() * gasProperties[kk];
        mixture1 += mass1[kk]/totMass1 / gasProperties[kk].W() * gasProperties[kk];
    }

    scalar cp0 = mixture0.Cp(pAverage, tAverage);
    scalar cp1 = mixture1.Cp(pAverage, tAverage);

    scalar cv0 = mixture0.Cv(pAverage, tAverage);
    scalar cv1 = mixture1.Cv(pAverage, tAverage);

    scalar cpMean = 0.5 * (cp0 + cp1);
    scalar cvMean = 0.5 * (cv0 + cv1);

    scalar kMean = cpMean/cvMean;

    gammaCyl << runTime.theta() << "\t" << kMean << endl;

    scalar dpdTheta = (pAverage-pAvOld)/runTime.deltaTheta();
    scalar dVdTheta = (gSum(mesh.V()) - gSum(mesh.V0()))/runTime.deltaTheta();

    scalar pAverage = 0.5*(pAverage+pAvOld);
    scalar vAverage = 0.5*(gSum(mesh.V()) + gSum(mesh.V0()));

    scalar ahrr1 = kMean/(kMean-1.0) * pAverage * dVdTheta + 1.0 / (kMean-1.0) * vAverage * dpdTheta;
    ahrr1 *= scalar(nSectors);
    scalar ahrr2 = rohrTab  * nSectors + sum(surfHeat) * nSectors;

    scalar eTot1 = 0.0;
    forAll(rho, celli)
    {
        gasMixtureProperties mixture = 0.0 * gasProperties[0];

        forAll(Y, kk)
        {
            mixture += Y[kk][celli] / gasProperties[kk].W() * gasProperties[kk];
        }
        eTot1 += rho[celli]*mesh.V()[celli]*mixture.Es(p[celli], T[celli]);
    }
    reduce(eTot1, sumOp<scalar>());


    scalar ahrr3 = (eTot1 - eTot0)/runTime.deltaTheta()  * nSectors + pAverage * dVdTheta  * nSectors;
    scalar ahrr4 = ahrr3 - fvc::domainIntegrate(dieselSpray.heatTransferSource()).value() * nSectors / (runTime.rpm().value()*6.0);

    cylAhrr << runTime.theta() << "\t" << ahrr1 << "\t" << ahrr2 << "\t" << ahrr3 << "\t" << ahrr4 << endl;

}
//<----- ALREADY in writeLibICECombustionOutput.H

//-----> ALREADY in writeLibICEMixingOutput.H
{
    scalar totUKin = fvc::domainIntegrate(rho*magSqr(U)).value()/2.0;
    kUEnergyOut <<  runTime.theta() << "\t" << totUKin/cylMass << "\t" << totUKin*nSectors << endl;

    
    scalar zTreshold = 1e-3;

    scalar airInzThreshold = 0;
    scalar fuelInzThreshold = 0;

    forAll(rho, celli)
    {
        if(Z[celli] > zTreshold)
        {
            airInzThreshold += rho[celli]*mesh.V()[celli]*(1-Z[celli]);
            fuelInzThreshold += rho[celli]*mesh.V()[celli]*Z[celli];
        }
    }

    reduce(airInzThreshold, sumOp<scalar>());
    reduce(fuelInzThreshold, sumOp<scalar>());

    scalar totFuel = fvc::domainIntegrate(rho*Z).value();
    scalar totAir = fvc::domainIntegrate(rho*(1.0-Z)).value();

    airMassEntrainedOut  <<  runTime.theta() << "\t" << airInzThreshold << "\t" <<  fuelInzThreshold << "\t" << totFuel << "\t" << totAir << endl;
    

    const injectorType& it = dieselSpray.injectors()[0].properties();
    scalar Uinj = it.velocity(runTime.value());

    scalar afGlobal = 0;
    if(totFuel > SMALL)
    {
        afGlobal = totAir/totFuel;
    }
    scalar afEntrained = 0;
    if(fuelInzThreshold > SMALL)
    {
        afEntrained = airInzThreshold/fuelInzThreshold;
    }


    scalarField equivValuesForPollutants(15);
    scalarField massInEquivValues(15, 0);
    scalarField tempInEquivValues(15, 0);

    PtrList<scalarField> YinEquivValues(15);
    forAll(YinEquivValues, gi)
    {
        YinEquivValues.set
        (
            gi,
            new scalarField(Y.size(), 0)
        );
    }


    scalarField hInEquivValues(15, 0);

    equivValuesForPollutants[0] = 0.3; // 2
    equivValuesForPollutants[1] = 0.4; // 3
    equivValuesForPollutants[2] = 0.5; // 4
    equivValuesForPollutants[3] = 0.6; // 5
    equivValuesForPollutants[4] = 0.7; // 6
    equivValuesForPollutants[5] = 0.8; // 7
    equivValuesForPollutants[6] = 0.9; // 8
    equivValuesForPollutants[7] = 1.0; // 9
    equivValuesForPollutants[8] = 1.1; // 10
    equivValuesForPollutants[9] = 1.2; // 11
    equivValuesForPollutants[10] = 1.5; // 12
    equivValuesForPollutants[11] = 2.0; // 13
    equivValuesForPollutants[12] = 2.5; // 14
    equivValuesForPollutants[13] = 3; // 15
    equivValuesForPollutants[14] = 4; // 16

//    volScalarField equivRatio = (1.0-1.0/flamelets->stoichiometricMixtureFraction())/(1.0-1.0/(Z+SMALL));

    volScalarField equivRatio = (1.0/flamelets->stoichiometricMixtureFraction() - 1.0)/
                                (1.0/(Z+SMALL) - 1.0);

    Info << "equiv max = " << max(equivRatio).value() << ", equiv min = " << min(equivRatio).value() << ", stoich Z = " << flamelets->stoichiometricMixtureFraction() << endl;


    forAll(equivRatio, celli)
    {
        if(equivRatio[celli] <  equivValuesForPollutants[0] + 0.5 * (equivValuesForPollutants[1] - equivValuesForPollutants[0] ))
        {
            massInEquivValues[0] += rho[celli]*mesh.V()[celli];
            hInEquivValues[0] += rho[celli]*mesh.V()[celli]*h[celli];
            forAll(Y, ns)
            {
                YinEquivValues[0][ns] += rho[celli]*mesh.V()[celli]*Y[ns][celli];
            }
        }

        for(label equivi = 1; equivi < equivValuesForPollutants.size()-1; equivi++)
        {
            if
            (
                equivRatio[celli] >= equivValuesForPollutants[equivi] - 0.5 * (equivValuesForPollutants[equivi] - equivValuesForPollutants[equivi-1])
                &&
                equivRatio[celli] <  equivValuesForPollutants[equivi] + 0.5 * (equivValuesForPollutants[equivi+1] - equivValuesForPollutants[equivi])
            )
            {
                massInEquivValues[equivi] += rho[celli]*mesh.V()[celli];
                hInEquivValues[equivi] += rho[celli]*mesh.V()[celli]*h[celli];
                forAll(Y, ns)
                {
                    YinEquivValues[equivi][ns] += rho[celli]*mesh.V()[celli]*Y[ns][celli];
                }
            }
        }

        if(equivRatio[celli] >= equivValuesForPollutants[13] + 0.5 * (equivValuesForPollutants[14] - equivValuesForPollutants[13]))
        {
            massInEquivValues[14] += rho[celli]*mesh.V()[celli];
            hInEquivValues[14] += rho[celli]*mesh.V()[celli]*h[celli];
            forAll(Y, ns)
            {
                YinEquivValues[14][ns] += rho[celli]*mesh.V()[celli]*Y[ns][celli];
            }
        }

    }

    reduce(massInEquivValues, sumOp<scalarField>());
    forAll(YinEquivValues, gi)
    {
        reduce(YinEquivValues[gi], sumOp<scalarField>());
        YinEquivValues[gi] /= (massInEquivValues[gi]+SMALL);
        //Info << "Y in equiv values = \n" << YinEquivValues[gi]  << endl;
    }
    reduce(hInEquivValues, sumOp<scalarField>());

    forAll(massInEquivValues, gi)
    {

        gasMixtureProperties mixture = 0.0 * gasProperties[0];

        forAll(YinEquivValues[gi], ns)
        {
            mixture += YinEquivValues[gi][ns]/gasProperties[ns].W() * gasProperties[ns];
        }

        if(massInEquivValues[gi] > 1e-10)
        {
            tempInEquivValues[gi] = mixture.THa(hInEquivValues[gi]/massInEquivValues[gi], 1e5, 1000.0);
        }
        else
        {
            tempInEquivValues[gi] = 0.0;
        }

    }

    if(Pstream::master() || !Pstream::parRun())
    {

        massInEquivValuesOut << runTime.theta() << "\t";
        tempInEquivValuesOut << runTime.theta() << "\t";
        massFracInEquivValuesOut << runTime.theta() << "\t";

        forAll(massInEquivValues, gi)
        {
            massInEquivValuesOut << massInEquivValues[gi]*nSectors << "\t";
            tempInEquivValuesOut << tempInEquivValues[gi] << "\t";
            massFracInEquivValuesOut << massInEquivValues[gi]/sum(massInEquivValues) << "\t";
        }

        massInEquivValuesOut << endl;
        tempInEquivValuesOut << endl;
        massFracInEquivValuesOut << endl;

    }

    scalar meanYFuel = totFuel / cylMass;
    scalar avgAfRatio = totAir / (totFuel + SMALL);

    scalar YfuelVar = 0.0;

    forAll(rho, celli)
    {
        YfuelVar += ::sqr(meanYFuel - Z[celli]);
    }

    reduce(YfuelVar, sumOp<scalar>());

    scalar rhoSize = rho.size();
    reduce(rhoSize, sumOp<scalar>());

    scalar sigmaih = ::sqrt(avgAfRatio)/ (1.0 + avgAfRatio);
    scalar sigma = ::sqrt(YfuelVar/rhoSize);

    scalar ih = 1.0 - sigma/(sigmaih+SMALL);

    homogOut << runTime.theta() << "\t" << ih << endl;

    mixingSummary   << runTime.theta() << "\t"
                    << Uinj << "\t"
                    << ::sqrt(2.0/3.0*fvc::domainIntegrate(rho*turbulence->k()).value()/cylMass) << "\t"
                    << totUKin/cylMass << "\t"
                    << fvc::domainIntegrate(rho*turbulence->k()).value()/cylMass << "\t"
                    << rohrTab*nSectors << "\t"
                    << airInzThreshold << "\t"
                    << fuelInzThreshold << "\t"
                    << totFuel << "\t"
                    << totAir << "\t"
                    << afGlobal << "\t"     //11
                    << afEntrained << "\t"  //12
                    << ih << endl;

}
//<----- ALREADY in writeLibICEMixingOutput.H


if(ign.ignited())
{
    scalar burntSurfFromFR = XiIgnition.value() * 4.0 * constant::mathematical::pi * ::pow(flameRadius.value(), 2.0);
    scalar burntVolFromFR = 4.0/3.0 * constant::mathematical::pi * ::pow(flameRadius.value(), 3.0);

    scalar SigmaFromFR = (burntSurfFromFR/(burntVolFromFR+SMALL));

    volScalarField sigmaB = Xi*mag(fvc::grad(b));
    scalar burntVolume = 0;
    scalar burntSurface = 0;
    scalar fullyBurntVolume = 0;

    forAll(rho, celli)
    {
        burntSurface += sigmaB[celli] * mesh.V()[celli];
        burntVolume += rho[celli] * (1.0 - b[celli]) *  mesh.V()[celli] / rhob[celli];
        if(b[celli] < 0.01)
        {
            fullyBurntVolume += rho[celli] * (1.0 - b[celli]) *  mesh.V()[celli] / rhob[celli];
        }
    }

    reduce(burntSurface, sumOp<scalar>());
    reduce(burntVolume, sumOp<scalar>());
    reduce(fullyBurntVolume, sumOp<scalar>());

    scalar sigmaCFD = burntSurface/(burntVolume+SMALL);

    const ignitionSite& ignSite = ign.sites()[0];

    scalar cMean = 0.5 * max(normalizedC).value();

    scalar estFlameRadius = -GREAT;

    vector ignPosition = ignSite.location();

    forAll(mesh.C(), celli)
    {

        scalar curDist = mag(mesh.C()[celli] - ignPosition);

        if
        (
            normalizedC[celli] > cMean
            &&
            curDist > estFlameRadius
        )
        {
            estFlameRadius = curDist;
        }
    }

    reduce(estFlameRadius, maxOp<scalar>());

    scalar maxXi = max(Xi).value();

    flameWrinklingOut
        << runTime.theta() << "\t"          //1
        << flameRadius.value()  << "\t"     //2
        << estFlameRadius << "\t"           //3
        << XiIgnition.value() << "\t"       //4
        << SigmaFromFR << "\t"              //5
        << sigmaCFD << "\t"                 //6
        << stretch.value() << "\t"          //7
        << tAfterSpark << "\t"              //8
        << wrinklingFactor << "\t"          //9
        << maxXi //10
        << endl;

    XiOut
        << runTime.theta() << "\t"          //1
        << burntVolume  << "\t"     //2
        << fullyBurntVolume << "\t"
        << estFlameRadius << "\t"           //3
        << wrinklingFactor << "\t"          //9
        << maxXi //10
        << endl;

}

fkernelOut  << runTime.theta() << "\t"
            << mag(flameKernelPosition-ign.sites()[0].originalLocation()) << "\t"
            << mag(flameKernelVelocity) << "\t"
            << ZAtFlameKernelCell << "\t"
            << SuAtFlameKernelCell << "\t"
            << flameKernelPosition << "\t"
            << ign.sites()[0].originalLocation() << "\t"
            << endl;

