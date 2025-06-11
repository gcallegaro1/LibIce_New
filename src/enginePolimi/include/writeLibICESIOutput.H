scalar pOutMean = p.weightedAverage(mesh.V()).value();
scalar domainCylMass = fvc::domainIntegrate(rho).value();
scalar kOutMean = (turbulence->k())().weightedAverage(mesh.V()).value();
scalar epsOutMean = (turbulence->epsilon())().weightedAverage(mesh.V()).value();
scalar uPrimeOutMean = ::sqrt(2.0/3.0*(turbulence->k())().weightedAverage(mesh.V()).value());
scalar minTOut = min(T).value();
scalar maxTOut = max(T).value();
scalar minPOut = min(p).value();
scalar maxPOut = max(p).value();
scalar minbOut = min(b).value();
scalar maxbOut = max(b).value();
scalar minXiOut = min(Xi).value();
scalar maxXiOut = max(Xi).value();
scalar minXiEqStarOut = min(XiEqStar).value();
scalar maxXiEqStarOut = max(XiEqStar).value();

scalarList speciesCFDMassOut(Y.size(), 0.0);

scalar tOutMean = 0;
scalar tuOutMean = 0;

const ignitionSite& ignSite = ign.sites()[0];
scalar tAfterSpark = runTime.value() - ignSite.time();
vector ignPosition = ignSite.location();


//- Calculate each species mass over the CFD domain
forAll(speciesCFDMassOut, kk)
{
    speciesCFDMassOut[kk] = fvc::domainIntegrate(rho*Y[kk]).value();
}


//- Calculate average T
{
    scalar totEnthalpy = fvc::domainIntegrate(rho*h).value();
    scalarField massY(Y.size(), 0);
    forAll(massY, i)
    {
        massY[i] = fvc::domainIntegrate(rho*Y[i]).value();
    }
    massY /= domainCylMass;

    gasMixtureProperties mixture = 0.0 * gasProperties[0];
    forAll(massY, i)
    {
        mixture += massY[i] * gasProperties[i];
    }

    tOutMean = mixture.THa(totEnthalpy/domainCylMass, pOutMean, 1000.0);
}

//- Calculate average Tu
{
    scalar totUEnthalpy = fvc::domainIntegrate(rho*hu).value();
    scalarField massYu(Y.size(), 0);
    forAll(massYu, i)
    {
        massYu[i] = fvc::domainIntegrate(rho*Ytracers[i]).value();
    }
    massYu /= domainCylMass;

    gasMixtureProperties mixture = 0.0 * gasProperties[0];
    forAll(massYu, i)
    {
        mixture += massYu[i] * gasProperties[i];
    }

    tuOutMean = mixture.THa(totUEnthalpy/domainCylMass, pOutMean, 1000.0);
}


//- Calculate burnt mass over the CFD domain
scalar bMass = fvc::domainIntegrate(rho*normalizedC).value();


//- Calculate NOx mass from library over the CFD domain
scalar NOxMassOut = fvc::domainIntegrate(rho*NOx).value();


//- Calculate NOx mass over the CFD domain
scalar YNOPollutantMassOut = fvc::domainIntegrate(rho*YNOPollutant).value();


//- Write all average fields
if(Pstream::master() || !Pstream::parRun())
{
    Pav << runTime.timeName() << "\t" << pOutMean << endl;
    Tav << runTime.timeName() << "\t" << tOutMean << endl;
    Tuav << runTime.timeName() << "\t" << tuOutMean << endl;
    kav << runTime.timeName() << "\t" << kOutMean << endl;
    epsav << runTime.timeName() << "\t" << epsOutMean << endl;
    uprimeav << runTime.timeName() << "\t" << uPrimeOutMean << endl;
    
    //- Write total mass of each specie
    forAll(speciesTotMassOut, kk)
    {
        *speciesTotMassOut[kk] << runTime.timeName() << "\t" << speciesCFDMassOut[kk] * nSectors << endl;
    }
    
    //- Write burnt mass
    burntMass << runTime.timeName() << "\t" << bMass * nSectors << "\t" << tAfterSpark << endl;
    fracBurnt << runTime.timeName() << "\t" << bMass/domainCylMass << "\t" << tAfterSpark << endl;
    
    //- Write NOx reaction rate and mass
    NOxRRAv << runTime.timeName()  << "\t" << globalThermNOxLib * nSectors 
                                    << "\t" << globalThermNOxRR * nSectors 
                                    << "\t" << globalThermNOxDestr * nSectors << endl; //<--- KEEP - VERIFY about nSectors!!
    NOxMass << runTime.timeName() << "\t" << NOxMassOut * nSectors 
                                    << "\t" << YNOPollutantMassOut * nSectors << endl; //<--- NEW - VERIFY!!
    
    
    //- Write debug
    debug << runTime.timeName() << "\t"     //1 - current time
        << minTOut << "\t"                  //2 - min T [K]
        << maxTOut << "\t"                  //3 - max T [K]
        << minPOut/1.0e5 << "\t"            //4 - min P [bar]
        << maxPOut/1.0e5 << "\t"            //5 - max P [bar]
        << minbOut << "\t"                  //6 - min b [-]
        << maxbOut << "\t"                  //7 - max b [-]
        << minXiOut << "\t"                 //8 - min Xi [-]
        << maxXiOut << "\t"                 //9 - max Xi [-]
        << minXiEqStarOut << "\t"           //10 - min XiEq [-]
        << maxXiEqStarOut << endl;          //11 - max XiEq [-]
}




//- Calculate SI stuff after ignition
if(ign.ignited())
{
    //- Calculate Sigma (flame surface density) from flameRadius (1D kernel model)
    scalar flameRadius = monoDimFlameKernels[0]().flameRadius();
    
    scalar burntSurfFromFR = XiIgnition.value() * 4.0 * constant::mathematical::pi * ::pow(flameRadius, 2.0);
    scalar burntVolFromFR = 4.0/3.0 * constant::mathematical::pi * ::pow(flameRadius, 3.0);

    scalar SigmaFromFR = (burntSurfFromFR/(burntVolFromFR+SMALL));
    
    
    //- Calculate, from CFD domain: burntVolume, fullyBurntVolume (where b<0.01) and Sigma (flame surface density)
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
    
    
    //- Calculate flame radius (at mean c value) on CFD domain
    scalar cMean = 0.5 * max(normalizedC).value();
    scalar estFlameRadius = -GREAT;
    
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


    //- Calculate max Xi value on CFD domain
    scalar maxXi = max(Xi).value();
    
    
    //- Calculate flame surface on CFD domain
    scalar flameSurfCFD = fvc::domainIntegrate(Xi*mag(fvc::grad(b))).value();
      
    
    //- Write SI stuff
    if(Pstream::master() || !Pstream::parRun())
    {
        XiOut   << runTime.timeName() << "\t"               //1 - current time
                << flameRadius << "\t"                      //2 - flame radius from 1D kernel model
                << estFlameRadius << "\t"                   //3 - flame radius from CFD domain
                << XiIgnition.value() << "\t"               //4 - laminar-to-turbulent flame transition factor (as wrinklingFactor)
                << SigmaFromFR << "\t"                      //5 - Sigma from flameRadius (1D kernel model)
                << sigmaCFD << "\t"                         //6 - Sigma from CFD domain
                << stretch.value() << "\t"                  //7 - laminar flame stretch (1D kernel model)
                << tAfterSpark << "\t"                      //8 - time elapsed from spark-advance
                << wrinklingFactor << "\t"                  //9 - laminar-to-turbulent flame transition factor
                << maxXi << "\t"                            //10 - maximum Xi value in CFD domain
                << burntVolume * nSectors  << "\t"          //11 - total burnt volume
                << fullyBurntVolume * nSectors << endl;     //12 - total fully burnt volume
              
        //- Write total flame surface
        flameSurfOut << runTime.timeName() << "\t" << flameSurfCFD * nSectors << endl; 
    }

    //- Find the cell with minimum/maximum Su
    //  and extract the corresponding P, Tu, Eqvr and actualEGR
    #include "writeSuInfo.H"
}




//- Calculate features of 1D flame kernel model
{
    //- Calculate traslation of 1D flame kernel from its original position
    vector flameKernelOrigPos = ign.sites()[0].originalLocation();
    scalar kernelTraslation = mag(flameKernelPosition - flameKernelOrigPos);
    
    //- Calculate 1D flame kernel traslation speed
    scalar kernelSpeed = mag(flameKernelVelocity);
      
    
    //- Write features of 1D flame kernel model
    if(Pstream::master() || !Pstream::parRun())
    {
        fKernelOut  << runTime.timeName() << "\t"       //1 - current time
                    << kernelTraslation << "\t"         //2 - 1D flame kernel traslation
                    << kernelSpeed << "\t"              //3 - 1D flame kernel traslation speed
                    << ZAtFlameKernelCell << "\t"       //4 - Z at 1D flame kernel position
                    << SuAtFlameKernelCell << "\t"      //5 - Su at 1D flame kernel position
                    << flameKernelPosition << "\t"      //6 - current 1D flame kernel position
                    << flameKernelOrigPos << endl;      //7 - original 1D flame kernel position
    }
}



