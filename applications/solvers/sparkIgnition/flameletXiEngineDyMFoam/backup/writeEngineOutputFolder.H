
TavOutput << runTime.theta() << "\t" << tAverage << endl;


PavOutput << runTime.theta() << "\t" << p.weightedAverage(mesh.V()).value() << endl;
TuavOutput << runTime.theta() << "\t" << tuAverage << endl;

massBalOutput << runTime.theta() << "\t" << cylMass*nSectors << endl;
volumeOutput << runTime.theta() << "\t" << sum(mesh.V()).value()*nSectors << endl;

kavOutput << runTime.theta() << "\t" << (turbulence->k())().weightedAverage(mesh.V()).value() << endl;
epsavOutput << runTime.theta() << "\t" << (turbulence->epsilon())().weightedAverage(mesh.V()).value() << endl;
uprimeavOutput << runTime.theta() << "\t" << ::sqrt(2.0/3.0*(turbulence->k())().weightedAverage(mesh.V()).value()) << endl;


engineCoNOutput <<  runTime.theta() << "\t" << CoNum << endl;

cumRoHROutput << runTime.timeName() << "\t"<<  globRoHR << endl;

RoHROutput << runTime.theta() << "\t" << rohrTab*nSectors << endl;

forAll(speciesMassOutput, kk)
{
    *speciesMassOutput[kk] << runTime.theta() << "\t" << fvc::domainIntegrate(rho*Youtput[kk]).value()/(flamelets->outputSpeciesW()[kk])/cylMass << endl;
    *speciesMolOutput[kk] << runTime.theta() << "\t" << fvc::domainIntegrate(rho*Youtput[kk]).value()/(flamelets->outputSpeciesW()[kk])/totCylMoles << endl;
    *speciesMolDryOutput[kk] << runTime.theta() << "\t" << fvc::domainIntegrate(rho*Youtput[kk]).value()/(flamelets->outputSpeciesW()[kk])/totCylMolesDry << endl;
}

if(mesh.foundObject<volScalarField>("soot"))
{
    const volScalarField& soot =
    const_cast<volScalarField&>
    (
        mesh.lookupObject<volScalarField>("soot")
    );

    sootMassOutput << runTime.theta() << "\t" << fvc::domainIntegrate(rho*soot).value() * nSectors << endl;
    sootAvOutput << runTime.timeName() << "\t" << fvc::domainIntegrate(rho*soot).value()/gSum(mesh.V()) << endl;

}


pollNOOutput << runTime.theta() << "\t" << ppmNO/totCylMolesDry << endl;
pollNOLibOutput << runTime.theta() << "\t" << ppmNOLib/totCylMolesDry << endl;
pollNOWetOutput << runTime.theta() << "\t" << ppmNO/totCylMoles << endl;
pollNOWetLibOutput << runTime.theta() << "\t" << ppmNOLib/totCylMoles << endl;
pollNOMixOutput << runTime.theta() << "\t" << ppmNOMix/totCylMolesDry << endl;
pollNOWetMixOutput << runTime.theta() << "\t" << ppmNOMix/totCylMoles << endl;

NOxRRAvOutput << runTime.theta()  << "\t" << globalThermNOxLib << "\t" << globalThermNOxRR << "\t" << globalThermNOxDestr << endl;


burntMassOutput << runTime.theta() << "\t" << bMass;
fracBurntOutput << runTime.theta() << "\t" << bMass/cylMass;

forAll(speciesTotMassOutput, kk)
{
    *speciesTotMassOutput[kk] << runTime.timeName() << "\t" << fvc::domainIntegrate(rho*Y[kk]).value() << endl;
}


deltaMassOutput << runTime.timeName() << "\t" << totMassCurr - totMass0 << "\t" << (massRho1-massRho0) << endl;
totFuelOutput <<  runTime.theta() << "\t" << fvc::domainIntegrate(rho*Z).value() << "\t" << (massRhoZ1-massRhoZ0) << endl;

cMaxOutput << runTime.timeName() << "\t" << max(normalizedC).value() << "\t" << max(c).value() << "\t" << ZAtMaxC << endl;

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

    cylAhrrOutput << runTime.theta() << "\t" << ahrr1 << "\t" << ahrr2 << "\t" << ahrr3 << "\t" << ahrr4 << endl;

}

if
(
    !Pstream::parRun()
    ||
    (Pstream::parRun() && Pstream::master())
)
{
        heatOutput << runTime.timeName() << " ";

        forAll(surfHeat, kk)
        {
            heatOutput << surfHeat[kk] * nSectors  << "\t" ;
        }

        heatOutput << endl;

        totHeatOutOutput << runTime.timeName() << "\t" << sum(surfHeat) * nSectors  << endl;

		//- Predicted flame radius for computing averaged features on surrounding fresh mixture
		predictFRad		<< runTime.timeName() << "   " << flameRadius.value() << endl;
}

