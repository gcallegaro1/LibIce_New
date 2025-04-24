#ifdef _haNative
const volScalarField& h = thermo.he();
#endif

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

#ifdef _withSpray
    forAll(parcels.injectors(), inji)
    {
        curInjectedMass += parcels.injectors()[inji].massInjected();
    }
#endif



#ifndef _sparkIgnitionModel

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
    
#endif



Info << "Max T = " << max(T) << " K" << endl;
Info << "Min T = " << min(T) << " K" << endl;
Info << "Max p = " << max(p)/1.0e5 << " bar" << endl;

scalar totDomainMass = fvc::domainIntegrate(rho).value();
scalar totDomainVolume = gSum(mesh.V());

scalar maxT = max(T.internalField()).value();
reduce(maxT, maxOp<scalar>());

if(procToWrite)
{
    maxTfile << runTime.timeName() << "\t" << maxT  << endl;
}



#ifndef _sparkIgnitionModel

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

    scalar rohrRif = 0.0;

    forAll(mass0, ns)
    {
        rohrRif +=  (mass0[ns] - mass1[ns])*gasProperties[ns].Hf()/runTime.deltaTValue();
    }

    rohrRif *= nSectors;
    
#endif


globRoHR += rohrRif  * runTime.deltaTValue();

scalar gRoHROverInjMass = globRoHR/(curInjectedMass*nSectors + SMALL);
scalar gRoHROverTotFuel = globRoHR/(fvc::domainIntegrate(rho*Z).value()*nSectors  + SMALL);

if(procToWrite)
{
    cumRoHROut << runTime.timeName() << "\t" << globRoHR
                                << "\t" << gRoHROverInjMass
                                << "\t" << gRoHROverTotFuel
                                #ifdef _sparkIgnitionModel
                                << "\t" << tAfterSpark
                                #endif
                                << endl;
}

#ifdef _isEngineSolver
    Info << "pre RoHR" << endl;
    Info << "rpm = " << runTime.rpm() << endl;
    rohrRif /= (runTime.rpm().value()*6.0);

#endif

if(procToWrite)
{
    RoHR << runTime.timeName() << "\t" << rohrRif 
                                #ifdef _sparkIgnitionModel
                                << "\t" << tAfterSpark
                                #endif
                                << endl;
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
    deltaMassBomb << runTime.timeName() << "\t" << totMassCurr - totMass0 << endl;

    totFuelBomb <<  runTime.timeName() 
                << "\t" << totFuelMass
                << "\t" << cumEvapMass
                << "\t" << curInjectedMass
                << "\t" << totFuelMass/(max(totMassCurr - totMass0, SMALL))
                << "\t" << (curInjectedMass)/(max(totMassCurr - totMass0, SMALL))
                << "\t" << (curInjectedMass)/(max(totFuelMass, SMALL))
                << endl;

}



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
            mixture += Y[kk][celli] * gasProperties[kk];
        }
        eTot1 += rho[celli]*mesh.V()[celli]*mixture.Es(p[celli], T[celli]);
    }
    reduce(eTot1, sumOp<scalar>());


    scalar ahrr3 = (eTot1 - eTot0)/runTime.deltaTValue()  * nSectors + pAverage * dVdTheta  * nSectors;
    //scalar ahrr4 = ahrr3 - fvc::domainIntegrate(parcels.STotEnthalpy()).value() * nSectors ;
    scalar ahrr4 = ahrr3;
    #ifdef _withSpray
        ahrr4 -= fvc::domainIntegrate(parcels.STotEnthalpy()).value() * nSectors;
    #endif

    if(procToWrite)
    {
        ahrrOut << runTime.timeName() << "\t" << ahrr1 << "\t" << ahrr2 << "\t" << ahrr3 << "\t" << ahrr4 
        << "\t" << kMean << "\t" << cpMean << endl;
    }
}


#ifdef _flameletCombustionModel

    
    #ifndef _dualFuelRIF
    
    PtrList<scalarField> mass1InFlamelets(nFlamelets);
    forAll(mass1InFlamelets, mi)
    {
        mass1InFlamelets.set
        (
            mi,
            new scalarField(Y.size(), 0.0)
        );
    }

    #else

    PtrList<scalarField> mass1InFlamelets(nTotalFlamelets);
    forAll(mass1InFlamelets, mi)
    {
        mass1InFlamelets.set
        (
            mi,
            new scalarField(Y.size(), 0.0)
        );
    }

    #endif

    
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


    #ifndef _dualFuelRIF
    scalarField rohrInFlamelet(nFlamelets, 0);
    #else
    scalarField rohrInFlamelet(nTotalFlamelets, 0);
    #endif

    forAll(mass1InFlamelets, nf)
    {
        forAll(mass1InFlamelets[nf], ns)
        {
            rohrInFlamelet[nf] +=  (mass0InFlamelets[nf][ns] - mass1InFlamelets[nf][ns])*gasProperties[ns].Hf()/runTime.deltaTValue();
        }
    }

#endif




label outputSpeciesSize = 0;

#if defined(_flameletCombustionModel)
    outputSpeciesSize = fLibrary->outputSpecies().size();
#elif defined(_sparkIgnitionModel)
    outputSpeciesSize = 1; //dummy value
#endif

#ifdef _tabulatedKinetics

    Info << "Tabulated" << endl;

    scalar cylMass = fvc::domainIntegrate(rho).value();
        
    scalar totCylMolesDry = 0.0;
    scalar totCylMoles = 0.0;

    //Info << "Tabulated, Y start" << endl;

    forAll(Y, ns)
    {
        totCylMoles += fvc::domainIntegrate(rho*Y[ns]/gasProperties[ns].W()).value();
        if(Y[ns].name() != "H2O")
        {
             totCylMolesDry += fvc::domainIntegrate(rho*Y[ns]/gasProperties[ns].W()).value();
        }
    }

    //Info << "Tabulated, Y end" << endl;

    //Info << "Tabulated,size 1= " << speciesMass.size() << endl;
    //Info << "Tabulated,size 2= " << speciesMol.size() << endl;
    //Info << "Tabulated,size 3= " << speciesMolDry.size() << endl;
    //Info << "Tabulated,outputSpeciesW = " << flamelets->outputSpeciesW().size() << endl;
    
    
    #ifndef _sparkIgnitionModel
    
    forAll(speciesMass, kk)
    {
        
        *speciesMass[kk] << runTime.timeName() << "\t" << fvc::domainIntegrate(rho*Youtput[kk]).value()/cylMass << endl;
        
        #ifdef _multipleKinTables    
            *speciesMol[kk] << runTime.timeName() << "\t" << fvc::domainIntegrate(rho*Youtput[kk]).value()/(flamelets.outputSpeciesW()[kk])/totCylMoles << endl;
            *speciesMolDry[kk] << runTime.timeName() << "\t" << fvc::domainIntegrate(rho*Youtput[kk]).value()/(flamelets.outputSpeciesW()[kk])/totCylMolesDry << endl;
        #else
            *speciesMol[kk] << runTime.timeName() << "\t" << fvc::domainIntegrate(rho*Youtput[kk]).value()/(flamelets->outputSpeciesW()[kk])/totCylMoles << endl;
            *speciesMolDry[kk] << runTime.timeName() << "\t" << fvc::domainIntegrate(rho*Youtput[kk]).value()/(flamelets->outputSpeciesW()[kk])/totCylMolesDry << endl;
        #endif
    }
    
    #endif
    
    Info << "Tabulated, write" << endl;

#endif


#if (defined(_flameletCombustionModel) || defined(_sparkIgnitionModel)) 

Info << "pre virtualFuel" << endl;

if(!virtualFuel)
{

    #ifdef _flameletCombustionModel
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
                scalar specMass = fvc::domainIntegrate(rho*Y[outputSpeciesIndex[kk]]).value();
                scalar specMassFrac = specMass/cylMass;
                scalar specMassFracWork = (max(specMass, VSMALL))*3.6e9/((curWork/nSectors)+SMALL);
                scalar specMassFracFuel = (max(specMass, VSMALL))/(totFuelMass+SMALL);
                
                scalar specMol = specMass/gasProperties[outputSpeciesIndex[kk]].W();
                scalar specMolFrac = specMol/totMol;                
                scalar specMolFracDry = specMol/totMolDry;
                               
                if(procToWrite)
                {
                    *speciesMass[kk] << runTime.timeName() << "\t" << specMassFrac
                                                            << "\t" << specMassFracWork
                                                            << "\t" << specMassFracFuel
                                                            << endl;

                    *speciesMol[kk] << runTime.timeName() << "\t" <<  specMolFrac << endl;
                    *speciesMolDry[kk] << runTime.timeName() << "\t" <<  specMolFracDry << endl;
                }
            }
        }

        #ifdef _isEngineSolver
            #ifndef _spdfSolver
            //- pollNO
            scalar totNO = fvc::domainIntegrate(rho*YNOPollutant).value();
            scalar totMolNO = totNO/NOPoll.W();
            scalar ppmNO = totMolNO/(totMolDry+SMALL)*1e6;
            
            scalar pollNOFracWork = (max(totNO, VSMALL))*3.6e9/((curWork/nSectors)+SMALL);
            scalar pollNOFracFuel = (max(totNO, VSMALL))/(totFuelMass+SMALL);
            
            
            //- pollNO2
            scalar totNO2 = fvc::domainIntegrate(rho*YNO2Pollutant).value();
            scalar totMolNO2 = totNO2/NO2Poll.W();
            scalar ppmNO2 = totMolNO2/(totMolDry+SMALL)*1e6;
            
            scalar pollNO2FracWork = (max(totNO2, VSMALL))*3.6e9/((curWork/nSectors)+SMALL);
            scalar pollNO2FracFuel = (max(totNO2, VSMALL))/(totFuelMass+SMALL);
            
            
            //- pollN2O
            scalar totN2O = fvc::domainIntegrate(rho*YN2OPollutant).value();
            scalar totMolN2O = totN2O/N2OPoll.W();
            scalar ppmN2O = totMolN2O/(totMolDry+SMALL)*1e6;
            
            scalar pollN2OFracWork = (max(totN2O, VSMALL))*3.6e9/((curWork/nSectors)+SMALL);
            scalar pollN2OFracFuel = (max(totN2O, VSMALL))/(totFuelMass+SMALL);
            
            
            //- pollNOCFD
            scalar totNOCFD = fvc::domainIntegrate(rho*YNOPollutantCFD).value();
            scalar totMolNOCFD = totNOCFD/NOPoll.W();
            scalar ppmNOCFD = totMolNOCFD/(totMolDry+SMALL)*1e6;
            
            scalar pollNOCFDFracWork = (max(totNOCFD, VSMALL))*3.6e9/((curWork/nSectors)+SMALL);
            scalar pollNOCFDFracFuel = (max(totNOCFD, VSMALL))/(totFuelMass+SMALL);
            
            
            //- pollNOCFDRIFSource
            scalar totNOCFDRifS = fvc::domainIntegrate(rho*YNOCFDRifSource).value();
            scalar totMolNOCFDRifS = totNOCFDRifS/NOPoll.W();
            scalar ppmNOCFDRifS = totMolNOCFDRifS/(totMolDry+SMALL)*1e6;
            
            scalar pollNOCFDRifSFracWork = (max(totNOCFDRifS, VSMALL))*3.6e9/((curWork/nSectors)+SMALL);
            scalar pollNOCFDRifSFracFuel = (max(totNOCFDRifS, VSMALL))/(totFuelMass+SMALL);
            
            
            
            if(procToWrite)
            {
                pollNO <<  runTime.timeName() << "\t" <<  ppmNO
                                                << "\t" << pollNOFracWork
                                                << "\t" << pollNOFracFuel
                                                << endl;
                                                
                pollNO2 <<  runTime.timeName() << "\t" <<  ppmNO2
                                                << "\t" << pollNO2FracWork
                                                << "\t" << pollNO2FracFuel
                                                << endl;
                                                
                pollN2O <<  runTime.timeName() << "\t" <<  ppmN2O
                                                << "\t" << pollN2OFracWork
                                                << "\t" << pollN2OFracFuel
                                                << endl;
                                                
                pollNOCFD <<  runTime.timeName() << "\t" <<  ppmNOCFD
                                                << "\t" << pollNOCFDFracWork
                                                << "\t" << pollNOCFDFracFuel
                                                << endl;
                                                
                pollNOCFDRIFSource <<  runTime.timeName() << "\t" <<  ppmNOCFDRifS
                                                            << "\t" << pollNOCFDRifSFracWork
                                                            << "\t" << pollNOCFDRifSFracFuel
                                                            << endl;
            }
            #endif
        #endif
    #endif
}
else
{

    scalar totMol = 0.0;

    if(outputSpeciesSize == 0)
    {
        #ifdef _flameletCombustionModel
            forAll(Youtput, kk)
            {
                totMol += fvc::domainIntegrate(rho*Youtput[kk]).value()/flamelets[0]().gasProperties()[outputSpeciesIndex[kk]].W();
            }
        #endif
    }
    else
    {
        forAll(Y, i)
        {
            totMol += fvc::domainIntegrate(rho*Y[i]).value()/gasProperties[i].W();
        }
    }

    scalar totMolDry = 0.0;

    if(outputSpeciesSize == 0)
    {
        #ifdef _flameletCombustionModel
            forAll(Youtput, kk)
            {
                if(outputSpecies[kk] != "H2O")
                {
                    totMolDry += fvc::domainIntegrate(rho*Youtput[kk]).value()/flamelets[0]().gasProperties()[outputSpeciesIndex[kk]].W();
                }
            }
        #endif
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

    if(outputSpeciesSize == 0)
    {
        #ifdef _flameletCombustionModel
            forAll(speciesMass, kk)
            {

                {
                    scalar specMass = fvc::domainIntegrate(rho*Youtput[kk]).value();
                    scalar specMassFrac = specMass/(cylMass+SMALL);
                    scalar specMassFracWork = (max(specMass, VSMALL))*3.6e9/((curWork/nSectors)+SMALL);
                    scalar specMassFracFuel = (max(specMass, VSMALL))/(totFuelMass+SMALL);
                    
                    scalar specMol = specMass/flamelets[0]().gasProperties()[outputSpeciesIndex[kk]].W();
                    scalar specMolFrac = specMol/(totMol+SMALL);                    
                    scalar specMolFracDry = specMol/(totMolDry+SMALL);
                                   
                    if(procToWrite)
                    {
                        *speciesMass[kk] << runTime.timeName() << "\t" << specMassFrac
                                                                << "\t" << specMassFracWork
                                                                << "\t" << specMassFracFuel
                                                                << endl;

                        *speciesMol[kk] << runTime.timeName() << "\t" <<  specMolFrac << endl;
                        *speciesMolDry[kk] << runTime.timeName() << "\t" <<  specMolFracDry << endl;
                        
                        Info << "Species = " << Youtput[kk].name() 
                            << ", tot = " << specMass
                            << ", totMol = " << specMol
                            << ", ppm = " << specMolFracDry*1e6 << endl;
                    }
                }
            }

            forAll(pollSpeciesMass, kk)
            {

                {
                    scalar pollSpecMass = fvc::domainIntegrate(rho*YPollutants[kk]).value();
                    scalar pollSpecMassFrac = pollSpecMass/(cylMass+SMALL);
                    scalar pollSpecMassFracWork = (max(pollSpecMass, VSMALL))*3.6e9/((curWork/nSectors)+SMALL);
                    scalar pollSpecMassFracFuel = (max(pollSpecMass, VSMALL))/(totFuelMass+SMALL);
                    
                    scalar pollSpecMol = pollSpecMass/flamelets[0]().gasProperties()[RRSpeciesIndex[kk]].W();
                    scalar pollSpecMolFrac = pollSpecMol/(totMol+SMALL);                    
                    scalar pollSpecMolFracDry = pollSpecMol/(totMolDry+SMALL);
                                   
                    if(procToWrite)
                    {
                        *pollSpeciesMass[kk] << runTime.timeName() << "\t" << pollSpecMassFrac
                                                                << "\t" << pollSpecMassFracWork
                                                                << "\t" << pollSpecMassFracFuel
                                                                << endl;

                        *pollSpeciesMol[kk] << runTime.timeName() << "\t" <<  pollSpecMolFrac << endl;
                        *pollSpeciesMolDry[kk] << runTime.timeName() << "\t" <<  pollSpecMolFracDry << endl;
                        
                        Info << "Species = " << YPollutants[kk].name()
                            << ", tot = " << pollSpecMass
                            << ", totMol = " << pollSpecMol
                            << ", ppm = " << pollSpecMolFracDry*1e6 << endl;
                    }
                }
            }
        #endif
    }
    else
    {
        forAll(speciesMass, kk)
        {

            {
                scalar outputSpecieW = SMALL;

                #if defined(_flameletCombustionModel)
                    outputSpecieW = flamelets[0]().gasProperties()[outputSpeciesIndex[kk]].W();
                #elif defined(_sparkIgnitionModel)
                    #ifdef _multipleKinTables
                        outputSpecieW = flamelets.outputSpeciesW()[kk];
                    #else
                        outputSpecieW = flamelets->outputSpeciesW()[kk];
                    #endif
                #endif


                scalar specMass = fvc::domainIntegrate(rho*Youtput[kk]).value();
                scalar specMassFrac = specMass/(cylMass+SMALL);
                scalar specMassFracWork = (max(specMass, VSMALL))*3.6e9/((curWork/nSectors)+SMALL);
                scalar specMassFracFuel = (max(specMass, VSMALL))/(totFuelMass+SMALL);
                
                scalar specMol = specMass/outputSpecieW;
                scalar specMolFrac = specMol/(totMol+SMALL);                    
                scalar specMolFracDry = specMol/(totMolDry+SMALL);
                               
                if(procToWrite)
                {
                    *speciesMass[kk] << runTime.timeName() << "\t" << specMassFrac
                                                            << "\t" << specMassFracWork
                                                            << "\t" << specMassFracFuel
                                                            << endl;

                    *speciesMol[kk] << runTime.timeName() << "\t" <<  specMolFrac << endl;
                    *speciesMolDry[kk] << runTime.timeName() << "\t" <<  specMolFracDry << endl;
                    
                    Info << "Species = " << Youtput[kk].name() 
                        << ", tot = " << specMass
                        << ", totMol = " << specMol
                        << ", ppm = " << specMolFracDry*1e6 << endl;
                }
            }
        }
    }

    
    #ifdef _isEngineSolver
    
        //Dry NO PPM
        scalar totNO = fvc::domainIntegrate(rho*YNOPollutant).value();
        scalar totMolNO = totNO/NOPoll.W();
        scalar ppmNO = totMolNO/(totMolDry+SMALL)*1e6;
        scalar ppmNOMass = totNO/fvc::domainIntegrate(rho).value()*1e6;
        
        scalar pollNOFracWork = (max(totNO, VSMALL))*3.6e9/((curWork/nSectors)+SMALL);
        scalar pollNOFracFuel = (max(totNO, VSMALL))/(totFuelMass+SMALL);
        
        if(procToWrite)
        {
            pollNO <<  runTime.timeName() << "\t" <<  ppmNO
                                            << "\t" << pollNOFracWork
                                            << "\t" << pollNOFracFuel
                                            << endl;
        }

        #ifdef _flameletCombustionModel
        
            //Dry NO2 PPM
            scalar totNO2 = fvc::domainIntegrate(rho*YNO2Pollutant).value();
            scalar totMolNO2 = totNO2/NO2Poll.W();
            scalar ppmNO2 = totMolNO2/(totMolDry+SMALL)*1e6;
            
            scalar pollNO2FracWork = (max(totNO2, VSMALL))*3.6e9/((curWork/nSectors)+SMALL);
            scalar pollNO2FracFuel = (max(totNO2, VSMALL))/(totFuelMass+SMALL);
            
            
            //Dry N2O PPM
            scalar totN2O = fvc::domainIntegrate(rho*YN2OPollutant).value();
            scalar totMolN2O = totN2O/N2OPoll.W();
            scalar ppmN2O = totMolN2O/(totMolDry+SMALL)*1e6;
            
            scalar pollN2OFracWork = (max(totN2O, VSMALL))*3.6e9/((curWork/nSectors)+SMALL);
            scalar pollN2OFracFuel = (max(totN2O, VSMALL))/(totFuelMass+SMALL);
            
            //Dry NOCFD PPM
            scalar totNOCFD = fvc::domainIntegrate(rho*YNOPollutantCFD).value();
            scalar totMolNOCFD = totNOCFD/NOPoll.W();
            scalar ppmNOCFD = totMolNOCFD/(totMolDry+SMALL)*1e6;
            
            scalar pollNOCFDFracWork = (max(totNOCFD, VSMALL))*3.6e9/((curWork/nSectors)+SMALL);
            scalar pollNOCFDFracFuel = (max(totNOCFD, VSMALL))/(totFuelMass+SMALL);
            
            //Dry NOCFDRIFSource PPM
            scalar totNOCFDRifS = fvc::domainIntegrate(rho*YNOCFDRifSource).value();
            scalar totMolNOCFDRifS = totNOCFDRifS/NOPoll.W();
            scalar ppmNOCFDRifS = totMolNOCFDRifS/(totMolDry+SMALL)*1e6;
            
            scalar pollNOCFDRifSFracWork = (max(totNOCFDRifS, VSMALL))*3.6e9/((curWork/nSectors)+SMALL);
            scalar pollNOCFDRifSFracFuel = (max(totNOCFDRifS, VSMALL))/(totFuelMass+SMALL);
            
            
            if(procToWrite)
            {
                pollNO2 <<  runTime.timeName() << "\t" <<  ppmNO2
                                                << "\t" << pollNO2FracWork
                                                << "\t" << pollNO2FracFuel
                                                << endl;
                                                
                pollN2O <<  runTime.timeName() << "\t" <<  ppmN2O
                                                << "\t" << pollN2OFracWork
                                                << "\t" << pollN2OFracFuel
                                                << endl;
                                                
                pollNOCFD <<  runTime.timeName() << "\t" <<  ppmNOCFD
                                                << "\t" << pollNOCFDFracWork
                                                << "\t" << pollNOCFDFracFuel
                                                << endl;
                                                
                pollNOCFDRIFSource <<  runTime.timeName() << "\t" <<  ppmNOCFDRifS
                                                            << "\t" << pollNOCFDRifSFracWork
                                                            << "\t" << pollNOCFDRifSFracFuel
                                                            << endl;
                                                            
                Info << "pollNO , tot = " << totNO
                        << ", totMol = " << totMolNO
                        << ", ppm = " << ppmNO 
                        << ", ppm by mass = " << ppmNOMass << endl;
            }

        #endif
        
        #if defined(_sparkIgnitionModel) || defined(_tabulatedKinetics)
            
            //Dry NOLib PPM
            scalar totNOLib = fvc::domainIntegrate(rho*NOx).value();
            scalar totMolNOLib = totNOLib/NOPoll.W();
            scalar ppmNOLib = totMolNOLib/(totMolDry+SMALL)*1e6;
            
            //Dry NOMix PPM
            scalar totNOMix = fvc::domainIntegrate(rho*NOxMix).value();
            scalar totMolNOMix = totNOMix/NOPoll.W();
            scalar ppmNOMix = totMolNOMix/(totMolDry+SMALL)*1e6;
            
            
            //Wet NO, NOLib and NOMix PPM           
            scalar ppmNOWet = totMolNO/(totMol+SMALL)*1e6;           
            scalar ppmNOLibWet = totMolNOLib/(totMol+SMALL)*1e6;
            scalar ppmNOMixWet = totMolNOMix/(totMol+SMALL)*1e6;


            if(procToWrite)
            {
                pollNOLib << runTime.theta() << "\t" << ppmNOLib << endl;
                pollNOMix << runTime.theta() << "\t" << ppmNOMix << endl;
                                
                pollNOWet << runTime.theta() << "\t" << ppmNOWet << endl;
                pollNOWetLib << runTime.theta() << "\t" << ppmNOLibWet << endl;          
                pollNOWetMix << runTime.theta() << "\t" << ppmNOMixWet << endl;
            }
        
        #endif
    #endif

}

#endif


curPFromRif += dpdtAv*runTime.deltaTValue();

if(procToWrite)
{
    rifPav << runTime.timeName() << "\t" << curPFromRif << endl;
}


#ifdef _flameletCombustionModel
    scalar totSootMass = fvc::domainIntegrate(rho*sootCFD).value();
    
    if(procToWrite)
    {
        sootMass << runTime.timeName() << "\t" << totSootMass * nSectors << endl;
    }
#endif


if(mesh.foundObject<volScalarField>("soot"))
{
    const volScalarField& soot =
    const_cast<volScalarField&>
    (
        mesh.lookupObject<volScalarField>("soot")
    );

    scalar totSootMassCFD = fvc::domainIntegrate(rho*soot).value();
    scalar avSootDensity = totSootMassCFD/gSum(mesh.V());
    scalar totSootMassCFDFracWork = totSootMassCFD*3.6e9/((curWork/nSectors)+SMALL);
    scalar totSootMassCFDFracFuel = totSootMassCFD/(totFuelMass+SMALL);
    
    if(procToWrite)
    {
        sootMassCFD << runTime.timeName() << "\t" << totSootMassCFD * nSectors << endl;

        sootCFDAv << runTime.timeName() << "\t" << avSootDensity
                                        << "\t" <<  totSootMassCFDFracWork
                                        << "\t" <<  totSootMassCFDFracFuel
                                        << endl;
    }
}


scalar totFuelToWork = totFuelMass/((curWork/nSectors)+SMALL);
scalar totFuelToWork2 = totFuelMass*3.6e9/((curWork/nSectors)+SMALL);

if(procToWrite)
{
    isfc << runTime.timeName() << "\t" << totFuelToWork << "\t" << totFuelToWork2 << endl;
}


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

    scalar maxNotNormCValue = max(c).value();
    
    if(procToWrite)
    {
        maxCOut << runTime.timeName() << token::TAB << maxCValue << token::TAB << maxNotNormCValue << token::TAB << ZAtMaxC << endl;
    }
#endif


#if defined(_tabulatedKinetics) && !defined(_sparkIgnitionModel) 

    #ifdef _isEngineSolver
    
    totCylMolesDry = 0.0;
    totCylMoles = 0.0;
    
    forAll(Y, ns)
    {
        totCylMoles += fvc::domainIntegrate(rho*Y[ns]/gasProperties[ns].W()).value();
        if(Y[ns].name() != "H2O")
        {
             totCylMolesDry += fvc::domainIntegrate(rho*Y[ns]/gasProperties[ns].W()).value();
        }
    }
    
        #ifndef _spdfSolver
        scalar ppmNO = fvc::domainIntegrate(rho*YNOPollutant/NOPoll.W()).value()*1e6;
        scalar ppmNOLib = fvc::domainIntegrate(rho*NOx/NOPoll.W()).value()*1e6;
        scalar ppmNOMix = fvc::domainIntegrate(rho*NOxMix/NOPoll.W()).value()*1e6;

        scalar NOxLibMass = fvc::domainIntegrate(rho*NOx).value();
        scalar NOxLibMassFrac = NOxLibMass/(cylMass+SMALL);
        scalar NOxLibMassFracWork = (max(NOxLibMass, VSMALL))*3.6e9/((curWork/nSectors)+SMALL);
        scalar NOxLibMassFracFuel = (max(NOxLibMass, VSMALL))/(totFuelMass+SMALL);

        scalar NOxMixMass = fvc::domainIntegrate(rho*NOxMix).value();
        scalar NOxMixMassFrac = NOxMixMass/(cylMass+SMALL);
        scalar NOxMixMassFracWork = (max(NOxMixMass, VSMALL))*3.6e9/((curWork/nSectors)+SMALL);
        scalar NOxMixMassFracFuel = (max(NOxMixMass, VSMALL))/(totFuelMass+SMALL);


        if(procToWrite)
        {

            pollNO << runTime.timeName() << "\t" << ppmNO/totCylMolesDry << endl;
            pollNOLib << runTime.timeName() << "\t" << ppmNOLib/totCylMolesDry << "\t" << NOxLibMassFrac << "\t" << NOxLibMassFracWork << "\t" << NOxLibMassFracFuel << endl;
            pollNOWet << runTime.timeName() << "\t" << ppmNO/totCylMoles << endl;
            pollNOWetLib << runTime.timeName() << "\t" << ppmNOLib/totCylMoles << endl;
            pollNOMix << runTime.timeName() << "\t" << ppmNOMix/totCylMolesDry << "\t" << NOxMixMassFrac << "\t" << NOxMixMassFracWork << "\t" << NOxMixMassFracFuel << endl;
            pollNOWetMix << runTime.timeName() << "\t" << ppmNOMix/totCylMoles << endl;
        }
        #endif    

    #endif
    
#endif
