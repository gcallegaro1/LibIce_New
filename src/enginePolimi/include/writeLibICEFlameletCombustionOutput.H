bool procToWrite
(
    !Pstream::parRun()
    ||
    (
        Pstream::parRun()
        &&
        Pstream::master()
    )
);

scalar curInjectedMass = 0; //dieselSpray.injectedMass(runTime.value());

forAll(parcels.injectors(), inji)
{
    curInjectedMass += parcels.injectors()[inji].massInjected();
}

scalar pAvg = p.weightedAverage(mesh.V()).value();
scalar totCylinderMass = fvc::domainIntegrate(rho).value();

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

Info << "Max T = " << max(T) << " K" << endl;
Info << "Min T = " << min(T) << " K" << endl;
Info << "Max p = " << max(p)/1.0e5 << " bar" << endl;

scalar totDomainMass = fvc::domainIntegrate(rho).value();
scalar totDomainVolume = gSum(mesh.V());

scalar maxT = max(T.internalField()).value();
reduce(maxT, maxOp<scalar>());

maxTfile << runTime.timeName() << "\t" << maxT  << endl;

scalarField mass1(Y.size(), 0.0);

forAll(mass1, ns)
{
    mass1[ns] =
                    fvc::domainIntegrate(rho*Y[ns]).value()
                    -
                    fvc::domainIntegrate
                    (
                        parcels.Srho(ns)
                    ).value()*runTime.deltaTValue();
}

scalar rohrRif = 0.0;

forAll(mass0, ns)
{
    rohrRif +=  (mass0[ns] - mass1[ns])*gasProperties[ns].Hf()/runTime.deltaTValue();
}

rohrRif *= nSectors;

globRoHR += rohrRif  * runTime.deltaTValue();

cumRoHROut << runTime.timeName() << "\t" << globRoHR
                            << "\t" << globRoHR/(curInjectedMass*nSectors + SMALL)
                            << "\t" << globRoHR/(fvc::domainIntegrate(rho*Z).value()*nSectors  + SMALL) << endl;

#ifdef _isEngineSolver

    rohrRif /= (runTime.rpm().value()*6.0);

#endif

if(procToWrite)
{
    RoHR << runTime.timeName() << "\t" << rohrRif  << endl;
}


scalar maxZDomain = max(Z).value();

if(procToWrite)
{
    maxZBomb << runTime.timeName() << "\t" << maxZDomain  << endl;
}

scalar totMassCurr = fvc::domainIntegrate(rho).value();

scalar massRho1 = fvc::domainIntegrate(rho).value();
scalar massRhoZ1 = fvc::domainIntegrate(rho*Z).value();

scalar totFuelMass = fvc::domainIntegrate(rho*Z).value();



if(procToWrite)
{
    deltaMassBomb << runTime.timeName() << "\t" << totMassCurr - totMass0 << "\t"  << endl;

    totFuelBomb <<  runTime.timeName() 
                << "\t" << totFuelMass
                << "\t" << cumEvapMass
                << "\t" << totFuelMass/(max(totMassCurr - totMass0, SMALL))
                << "\t" << (curInjectedMass)/(max(totMassCurr - totMass0, SMALL))
                << "\t" << (curInjectedMass)/(max(totFuelMass, SMALL))
                << endl;

}

/*
if(!firstTimeStep)
{

    scalar cylMass = fvc::domainIntegrate(rho).value();

    scalar totUKin = fvc::domainIntegrate(rho*magSqr(U)).value()/2.0;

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
    scalar Uinj = parcels.injectors()[0].velocity(runTime.value()) ; //it.velocity(runTime.value());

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

    scalar tkeAvg = fvc::domainIntegrate(rho*turbulence->k()).value();

    if(procToWrite)
    {
        mixingSummary   << runTime.value() << "\t"                                                                      // 1
                        << Uinj << "\t"                                                                                 // 2
                        << ::sqrt(2.0/3.0*tkeAvg)/cylMass << "\t"            // 3
                        << totUKin/cylMass << "\t"                                                                      // 4
                        << tkeAvg/cylMass << "\t"                            // 5
                        << airInzThreshold << "\t"                                                                      // 6
                        << fuelInzThreshold << "\t"                                                                     // 7
                        << totFuel << "\t"                                                                              // 8
                        << totAir << "\t"                                                                               // 9
                        << afGlobal << "\t"                                                                             // 10
                        << afEntrained << endl;                                                                          // 11
    }
}
*/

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
        //mixture0 += mass0[kk]/totMass0 / gasProperties[kk].W() * gasProperties[kk];
        //mixture1 += mass1[kk]/totMass1 / gasProperties[kk].W() * gasProperties[kk];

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

    scalar dpdTheta = (pAvg-pAvOld)/runTime.deltaTValue();
    scalar dVdTheta = 0;

    scalar pAverage = 0.5*(pAvg+pAvOld);
    scalar vAverage = gSum(mesh.V());

    if(vForAhrr > SMALL)
    {
        vAverage = vForAhrr;
    }


    scalar ahrr1 = kMean/(kMean-1.0) * pAverage * dVdTheta + 1.0 / (kMean-1.0) * vAverage * dpdTheta;
    ahrr1 *= scalar(nSectors);
    scalar ahrr2 = rohrRif  * nSectors + sum(surfHeat) * nSectors;

    scalar eTot1 = 0.0;

    forAll(rho, celli)
    {
        gasHThermoPhysics mixture = 0.0 * gasProperties[0];

        forAll(Y, kk)
        {
            //mixture += Y[kk][celli] / gasProperties[kk].W() * gasProperties[kk];
            mixture += Y[kk][celli] * gasProperties[kk];
        }
        eTot1 += rho[celli]*mesh.V()[celli]*mixture.Es(p[celli], T[celli]);
    }
    reduce(eTot1, sumOp<scalar>());


    scalar ahrr3 = (eTot1 - eTot0)/runTime.deltaTValue()  * nSectors + pAverage * dVdTheta  * nSectors;
    scalar ahrr4 = ahrr3 - fvc::domainIntegrate(parcels.STotEnthalpy()).value() * nSectors ;

    if(procToWrite)
    {
        ahrrOut << runTime.timeName() << "\t" << ahrr1 << "\t" << ahrr2 << "\t" << ahrr3 << "\t" << ahrr4 << endl;
    }
}

#ifdef _flameletCombustionModel

PtrList<scalarField> mass1InFlamelets(nFlamelets);
forAll(mass1InFlamelets, mi)
{
    mass1InFlamelets.set
    (
        mi,
        new scalarField(Y.size(), 0.0)
    );
}

if(!firstTimeStep)
{
    forAll(mass1InFlamelets, mi)
    {
        forAll(mass1InFlamelets[mi], ns)
        {
            mass1InFlamelets[mi][ns] = (fvc::domainIntegrate(rho*Y[ns]*If[mi])).value() - fvc::domainIntegrate(parcels.Srho(ns)*If[mi]).value
()*runTime.deltaTValue();
        }
    }
}


scalarField rohrInFlamelet(nFlamelets, 0);

forAll(mass1InFlamelets, nf)
{
    forAll(mass1InFlamelets[nf], ns)
    {
        rohrInFlamelet[nf] +=  (mass0InFlamelets[nf][ns] - mass1InFlamelets[nf][ns])*gasProperties[ns].Hf()/runTime.deltaTValue();
    }
}

#endif


#ifdef _flameletCombustionModel

if(!virtualFuel)
{

    scalar totMol = 0.0;

    forAll(Y, kk)
    {
        totMol += fvc::domainIntegrate(rho*Y[kk]).value()/gasProperties[kk].W();
    }

    scalar totMolDry = 0.0;

    forAll(Y, kk)
    {
        if(Y[kk].name() != "H2O")
        {
            totMolDry += fvc::domainIntegrate(rho*Y[kk]).value()/gasProperties[kk].W();
        }
    }


    scalar cylMass = fvc::domainIntegrate(rho).value();

    forAll(speciesMass, kk)
    {
        if(thermo.composition().contains(outputSpecies[kk]))
        {
            *speciesMass[kk] << runTime.timeName() << "\t" << fvc::domainIntegrate(rho*Y[outputSpeciesIndex[kk]]).value()/cylMass
                << "\t" << (max(fvc::domainIntegrate(rho*Y[outputSpeciesIndex[kk]]).value(), VSMALL))*3.6e6/((curWork/nSectors)+SMALL)
                << "\t" << (max(fvc::domainIntegrate(rho*Y[outputSpeciesIndex[kk]]).value(), VSMALL))/(totFuelMass+SMALL)
                << endl;

            *speciesMol[kk] << runTime.timeName() << "\t"
                            <<  fvc::domainIntegrate(rho*Y[outputSpeciesIndex[kk]]).value()/gasProperties[outputSpeciesIndex[kk]].W()/totMol << endl;
            *speciesMolDry[kk] << runTime.timeName() << "\t"
                            <<  fvc::domainIntegrate(rho*Y[outputSpeciesIndex[kk]]).value()/gasProperties[outputSpeciesIndex[kk]].W()/totMolDry << endl;
        }
    }

    #ifdef _isEngineSolver
        pollNO <<  runTime.timeName() << "\t" <<  fvc::domainIntegrate(rho*YNOPollutant).value()/NOPoll.W()/(totMolDry+SMALL)*1e6
            << "\t" << (max(fvc::domainIntegrate(rho*YNOPollutant).value(), VSMALL))*3.6e6/((curWork/nSectors)+SMALL)
            << "\t" << (max(fvc::domainIntegrate(rho*YNOPollutant).value(), VSMALL))/(totFuelMass+SMALL)
            << endl;

        pollNO2 <<  runTime.timeName() << "\t" <<  fvc::domainIntegrate(rho*YNO2Pollutant).value()/NOPoll.W()/(totMolDry+SMALL)*1e6
            << "\t" << (max(fvc::domainIntegrate(rho*YNO2Pollutant).value(), VSMALL))*3.6e6/((curWork/nSectors)+SMALL)
            << "\t" << (max(fvc::domainIntegrate(rho*YNO2Pollutant).value(), VSMALL))/(totFuelMass+SMALL)
            << endl;

        pollN2O <<  runTime.timeName() << "\t" <<  fvc::domainIntegrate(rho*YN2OPollutant).value()/NOPoll.W()/(totMolDry+SMALL)*1e6
            << "\t" << (max(fvc::domainIntegrate(rho*YN2OPollutant).value(), VSMALL))*3.6e6/((curWork/nSectors)+SMALL)
            << "\t" << (max(fvc::domainIntegrate(rho*YN2OPollutant).value(), VSMALL))/(totFuelMass+SMALL)
            << endl;


        pollNOCFD <<  runTime.timeName() << "\t" <<  fvc::domainIntegrate(rho*YNOPollutantCFD).value()/NOPoll.W()/(totMolDry+SMALL)*1e6
            << "\t" << (max(fvc::domainIntegrate(rho*YNOPollutantCFD).value(), VSMALL))*3.6e6/((curWork/nSectors)+SMALL)
            << "\t" << (max(fvc::domainIntegrate(rho*YNOPollutantCFD).value(), VSMALL))/(totFuelMass+SMALL)
            << endl;

        pollNOCFDRIFSource <<  runTime.timeName() << "\t" <<  fvc::domainIntegrate(rho*YNOCFDRifSource).value()/NOPoll.W()/(totMolDry+SMALL)*1e6
            << "\t" << (max(fvc::domainIntegrate(rho*YNOCFDRifSource).value(), VSMALL))*3.6e6/((curWork/nSectors)+SMALL)
            << "\t" << (max(fvc::domainIntegrate(rho*YNOCFDRifSource).value(), VSMALL))/(totFuelMass+SMALL)
            << endl;
    #endif
}
else
{

    scalar totMol = 0.0;

    if(fLibrary->outputSpecies().size() == 0)
    {
        forAll(Youtput, kk)
        {
            totMol += fvc::domainIntegrate(rho*Youtput[kk]).value()/flamelets[0]().gasProperties()[outputSpeciesIndex[kk]].W();
        }
    }
    else
    {
        forAll(Y, i)
        {
            totMol += fvc::domainIntegrate(rho*Y[i]).value()/gasProperties[i].W();
        }
    }

    scalar totMolDry = 0.0;

    if(fLibrary->outputSpecies().size() == 0)
    {
        forAll(Youtput, kk)
        {
            if(outputSpecies[kk] != "H2O")
            {
                totMolDry += fvc::domainIntegrate(rho*Youtput[kk]).value()/flamelets[0]().gasProperties()[outputSpeciesIndex[kk]].W();
            }
        }
    }
    else
    {
        forAll(Y, i)
        {
            if(Y[i].name() != "H2O")
            {
                totMolDry += fvc::domainIntegrate(rho*Y[i]).value()/gasProperties[i].W();
            }
        }
    }

    volScalarField Ytot = Youtput[0];
    for(label kk = 1; kk < Youtput.size(); kk++)
    {
        Ytot += Youtput[kk];
    }

    scalar cylMass = fvc::domainIntegrate(rho*Ytot).value();

    if(fLibrary->outputSpecies().size() == 0)
    {
        forAll(speciesMass, kk)
        {

            {
                *speciesMass[kk] << runTime.timeName() << "\t" << fvc::domainIntegrate(rho*Youtput[kk]).value()/(cylMass+SMALL)
                    << "\t" << (max(fvc::domainIntegrate(rho*Youtput[kk]).value(), VSMALL))*3.6e6/((curWork/nSectors)+SMALL)
                    << "\t" << (max(fvc::domainIntegrate(rho*Youtput[kk]).value(), VSMALL))/(totFuelMass+SMALL)
                    << endl;

                *speciesMol[kk] << runTime.timeName() << "\t"
                                <<  fvc::domainIntegrate(rho*Youtput[kk]).value()/flamelets[0]().gasProperties()[outputSpeciesIndex[kk]].W()/(totMol+SMALL) << endl;
                *speciesMolDry[kk] << runTime.timeName() << "\t"
                                <<  fvc::domainIntegrate(rho*Youtput[kk]).value()/flamelets[0]().gasProperties()[outputSpeciesIndex[kk]].W()/(totMolDry+SMALL) << endl;


                Info << "Species = " << Youtput[kk].name() << ", tot = " << fvc::domainIntegrate(rho*Youtput[kk]).value()
                        << ", totMol = " << fvc::domainIntegrate(rho*Youtput[kk]).value()/flamelets[0]().gasProperties()[outputSpeciesIndex[kk]].W()
                        << ", ppm = " << fvc::domainIntegrate(rho*Youtput[kk]).value()/flamelets[0]().gasProperties()[outputSpeciesIndex[kk]].W()*1e6/(totMolDry+SMALL) << endl;

            }
        }

        forAll(pollSpeciesMass, kk)
        {

            {
                *pollSpeciesMass[kk] << runTime.timeName() << "\t" << fvc::domainIntegrate(rho*YPollutants[kk]).value()/(cylMass+SMALL)
                    << "\t" << (max(fvc::domainIntegrate(rho*YPollutants[kk]).value(), VSMALL))*3.6e6/((curWork/nSectors)+SMALL)
                    << "\t" << (max(fvc::domainIntegrate(rho*YPollutants[kk]).value(), VSMALL))/(totFuelMass+SMALL)
                    << endl;

                *pollSpeciesMol[kk] << runTime.timeName() << "\t"
                                <<  fvc::domainIntegrate(rho*YPollutants[kk]).value()/flamelets[0]().gasProperties()[RRSpeciesIndex[kk]].W()/(totMol+SMALL) << endl;
                *pollSpeciesMolDry[kk] << runTime.timeName() << "\t"
                                <<  fvc::domainIntegrate(rho*YPollutants[kk]).value()/flamelets[0]().gasProperties()[RRSpeciesIndex[kk]].W()/(totMolDry+SMALL) << endl;


                Info << "Species = " << YPollutants[kk].name() << ", tot = " << fvc::domainIntegrate(rho*Youtput[kk]).value()
                        << ", totMol = " << fvc::domainIntegrate(rho*YPollutants[kk]).value()/flamelets[0]().gasProperties()[RRSpeciesIndex[kk]].W()
                        << ", ppm = " << fvc::domainIntegrate(rho*YPollutants[kk]).value()/flamelets[0]().gasProperties()[RRSpeciesIndex[kk]].W()*1e6/(totMolDry+SMALL) << endl;

            }
        }

    }
    else
    {
        forAll(speciesMass, kk)
        {

            {
                *speciesMass[kk] << runTime.timeName() << "\t" << fvc::domainIntegrate(rho*Youtput[kk]).value()/(cylMass+SMALL)
                    << "\t" << (max(fvc::domainIntegrate(rho*Youtput[kk]).value(), VSMALL))*3.6e6/((curWork/nSectors)+SMALL)
                    << "\t" << (max(fvc::domainIntegrate(rho*Youtput[kk]).value(), VSMALL))/(totFuelMass+SMALL) << endl;

                Info << "Species = " << Youtput[kk].name() << ", tot = " << fvc::domainIntegrate(rho*Youtput[kk]).value() << endl;

            }
        }
    }

    #ifdef _isEngineSolver

        pollNO <<  runTime.timeName() << "\t" <<  fvc::domainIntegrate(rho*YNOPollutant).value()/NOPoll.W()/(totMolDry+SMALL)*1e6
            << "\t" << (max(fvc::domainIntegrate(rho*YNOPollutant).value(), VSMALL))*3.6e6/((curWork/nSectors)+SMALL)
            << "\t" << (max(fvc::domainIntegrate(rho*YNOPollutant).value(), VSMALL))/(totFuelMass+SMALL)
            << endl;


        pollNO2 <<  runTime.timeName() << "\t" <<  fvc::domainIntegrate(rho*YNO2Pollutant).value()/(14.0+32.0)/(totMolDry+SMALL)*1e6
            << "\t" << (max(fvc::domainIntegrate(rho*YNO2Pollutant).value(), VSMALL))*3.6e6/((curWork/nSectors)+SMALL)
            << "\t" << (max(fvc::domainIntegrate(rho*YNO2Pollutant).value(), VSMALL))/(totFuelMass+SMALL)
            << endl;

        pollN2O <<  runTime.timeName() << "\t" <<  fvc::domainIntegrate(rho*YN2OPollutant).value()/(28.0+16.0)/(totMolDry+SMALL)*1e6
            << "\t" << (max(fvc::domainIntegrate(rho*YN2OPollutant).value(), VSMALL))*3.6e6/((curWork/nSectors)+SMALL)
            << "\t" << (max(fvc::domainIntegrate(rho*YN2OPollutant).value(), VSMALL))/(totFuelMass+SMALL)
            << endl;

        pollNOCFD <<  runTime.timeName() << "\t" <<  fvc::domainIntegrate(rho*YNOPollutantCFD).value()/NOPoll.W()/(totMolDry+SMALL)*1e6
            << "\t" << (max(fvc::domainIntegrate(rho*YNOPollutantCFD).value(), VSMALL))*3.6e6/((curWork/nSectors)+SMALL)
            << "\t" << (max(fvc::domainIntegrate(rho*YNOPollutantCFD).value(), VSMALL))/(totFuelMass+SMALL)
            << endl;

        pollNOCFDRIFSource <<  runTime.timeName() << "\t" <<  fvc::domainIntegrate(rho*YNOCFDRifSource).value()/NOPoll.W()/(totMolDry+SMALL)*1e6
            << "\t" << (max(fvc::domainIntegrate(rho*YNOCFDRifSource).value(), VSMALL))*3.6e6/((curWork/nSectors)+SMALL)
            << "\t" << (max(fvc::domainIntegrate(rho*YNOCFDRifSource).value(), VSMALL))/(totFuelMass+SMALL)
            << endl;

        Info << "pollNO, tot = " << fvc::domainIntegrate(rho*YNOPollutant).value() << ", totMol = " << fvc::domainIntegrate(rho*YNOPollutant).value()/NOPoll.W()
                << ", ppm = " << fvc::domainIntegrate(rho*YNOPollutant).value()/NOPoll.W()/(totMolDry+SMALL)*1e6
                << ", ppm by mass = " <<  fvc::domainIntegrate(rho*YNOPollutant).value()/fvc::domainIntegrate(rho).value()*1e6 << endl;

        Info << "PollNO file = " << fvc::domainIntegrate(rho*YNOPollutant).value()/NOPoll.W()/(totMolDry+SMALL)*1e6 << endl;

    #endif

}

#endif

curPFromRif += dpdtAv*runTime.deltaTValue();

rifPav << runTime.timeName() << "   " << curPFromRif << endl;

#ifdef _flameletCombustionModel
sootMass << runTime.timeName() << "\t" << fvc::domainIntegrate(rho*sootCFD).value() * nSectors << endl;
#endif
if(mesh.foundObject<volScalarField>("soot"))
{
    const volScalarField& soot =
    const_cast<volScalarField&>
    (
        mesh.lookupObject<volScalarField>("soot")
    );

    sootMassCFD << runTime.timeName() << "\t" << fvc::domainIntegrate(rho*soot).value() * nSectors << endl;

    sootCFDAv << runTime.timeName() << "\t" << fvc::domainIntegrate(rho*soot).value()/gSum(mesh.V())
                << "\t" <<  fvc::domainIntegrate(rho*soot).value()*3.6e6/((curWork/nSectors)+SMALL)
                << "\t" <<  fvc::domainIntegrate(rho*soot).value()/(totFuelMass+SMALL)
                << endl;

}

isfc << runTime.timeName() << "\t" << totFuelMass/(curWork/nSectors+SMALL) << "\t" << totFuelMass*3.6e6/((curWork/nSectors)+SMALL) << endl;

#ifdef _tabulatedKinetics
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



maxCOut << runTime.timeName() << token::TAB << max(normalizedC).value() << token::TAB << max(c).value() << token::TAB << ZAtMaxC << endl;

#endif

