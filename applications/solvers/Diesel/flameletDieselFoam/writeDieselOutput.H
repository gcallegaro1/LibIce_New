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

scalar pAverage = p.weightedAverage(mesh.V()).value();
scalar totCylinderMass = fvc::domainIntegrate(rho).value();
scalar tAverage = 0;
scalar tuAverage = 0;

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
        mixture += massY[i] * gasProperties[i];
    }

    tAverage = mixture.THa(totEnthalpy/totCylinderMass, pAverage, 1000.0);

}

Tav << runTime.timeName() << "\t" << tAverage << endl;

{
    scalar totUEnthalpy = fvc::domainIntegrate(rho*hu).value();
    scalarField massY(Y.size(), 0);
    forAll(massY, i)
    {
        massY[i] = fvc::domainIntegrate(rho*Ytracers[i]).value();
    }
    massY /= totCylinderMass;

    gasHThermoPhysics mixture = 0.0 * gasProperties[0];
    forAll(massY, i)
    {
        mixture += massY[i] * gasProperties[i];
    }

    tuAverage = mixture.THa(totUEnthalpy/totCylinderMass, pAverage, 1000.0);

}

Pav << runTime.timeName() << "\t" << p.weightedAverage(mesh.V()).value() << endl;
Tuav << runTime.timeName() << "\t" << tuAverage << endl;

Info << "Max T = " << max(T) << " K" << endl;
Info << "Min T = " << min(T) << " K" << endl;
Info << "Max p = " << max(p)/1.0e5 << " bar" << endl;


volume << runTime.timeName() << "\t" << sum(mesh.V()) << endl;

kav << runTime.timeName() << "\t" << (turbulence->k())().weightedAverage(mesh.V()).value() << endl;
epsav << runTime.timeName() << "\t" << (turbulence->epsilon())().weightedAverage(mesh.V()).value() << endl;


scalarField mass1(Y.size(), 0.0);

forAll(mass1, ns)
{
    mass1[ns] = (fvc::domainIntegrate(rho*Y[ns]).value()) - fvc::domainIntegrate(evapSpray[ns]).value()*runTime.deltaTValue();
}
        

scalar rohrTab = 0.0;

forAll(mass0, ns)
{
    rohrTab +=  (mass0[ns] - mass1[ns])*gasProperties[ns].Hf()/runTime.deltaTValue();
    Info << "Specie = " << Y[ns].name() << ", mass0 = " << mass0[ns] << ", mass1 = " << mass1[ns] << endl;

}

{
    if(Pstream::master())
    {
        RoHROut << runTime.value() << "\t" << rohrTab << endl;
    }
    
    globRoHR += rohrTab*runTime.deltaTValue();

    cumRoHR << runTime.timeName() << "\t"<<  globRoHR
                                << "\t" << globRoHR/(fvc::domainIntegrate(rho*Z).value()  + SMALL) << endl;
}






forAll(Y, i)
{
    Info << Y[i].name() << ", max = " << max(Y[i]).value() << ", min = " << min(Y[i]).value() << endl;
}

totFuelOut << runTime.value() << "\t" << fvc::domainIntegrate(rho*Z).value() << endl;

{

/*
    scalar nSectors = 1;
*/

/*
    if(dieselSpray.twoD())
    {
        nSectors = (2.0 * constant::mathematical::pi / dieselSpray.angleOfWedge());
    }
    
*/    
     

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

    scalar cp0 = mixture0.Cp(pAverage, tAverage);
    scalar cp1 = mixture1.Cp(pAverage, tAverage);

    scalar cv0 = mixture0.Cv(pAverage, tAverage);
    scalar cv1 = mixture1.Cv(pAverage, tAverage);

    scalar cpMean = 0.5 * (cp0 + cp1);
    scalar cvMean = 0.5 * (cv0 + cv1);

    scalar kMean = cpMean/cvMean;

    scalar dpdTheta = (pAverage-pAvOld)/runTime.deltaTValue();
    scalar dVdTheta = 0;

    scalar pAverage = 0.5*(pAverage+pAvOld);
    scalar vAverage = gSum(mesh.V());



    scalar ahrr1 = kMean/(kMean-1.0) * pAverage * dVdTheta + 1.0 / (kMean-1.0) * vAverage * dpdTheta;
    ahrr1 *= scalar(1.0);


 
    if(procToWrite)
    {
        ahrrOut << runTime.value() << "\t" << ahrr1 << "\t" << endl;
    }
    
    globAhrr += ahrr1*runTime.deltaTValue();

    cumAhrrOut << runTime.timeName() << "\t"<< globAhrr << "\t" << max(1e-10,globAhrr)/(globRoHR*1.0+1e-10) << endl;
   
    
}

