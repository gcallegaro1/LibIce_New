#ifdef _dualFuelRIF
List<OFstream*> ChiFlameletPtr(nTotalFlamelets);
#else
List<OFstream*> ChiFlameletPtr(nFlamelets);
#endif
forAll(ChiFlameletPtr, curFile)
{
    ChiFlameletPtr[curFile] = new OFstream(path+"/"+"ChiStMean"+Foam::name(curFile));
}


scalarField averageY(Y.size(), 0.0);

forAll(averageY, kk)
{
    averageY[kk] = fvc::domainIntegrate(Y[kk]*rho).value()/fvc::domainIntegrate(rho).value();
    Info << "average " << Y[kk].name() << " = " << averageY[kk] << endl;
}

scalar averageT = T.weightedAverage(mesh.V()).value();
scalar averageP = p.weightedAverage(mesh.V()).value();

Info << "average T = " << averageT << endl;
Info << "average p = " << averageP << endl;

scalar averageCv = 0;

gasHThermoPhysics mixture = .0 * averageY[0] * gasProperties[0];

forAll(Y, kk)
{
    mixture += averageY[kk]  * gasProperties[kk];
}

Info    << "Average Cv is " << mixture.Cv(averageP, averageT) << " J/(kg K), Average Cp is "
        << mixture.Cp(averageP, averageT) << " J/(kg K) , Average W is "
        << mixture.W() << ", kg/kmol" << ", k is " << mixture.Cp(averageP, averageT)/mixture.Cv(averageP, averageT)
        << ", R = " << mixture.Cp(averageP, averageT)-mixture.Cv(averageP, averageT)   << endl;

#ifdef _dualFuelRIF
List<OFstream*> TFlameletPtr(nTotalFlamelets);
#else
List<OFstream*> TFlameletPtr(nFlamelets);
#endif

forAll(TFlameletPtr, curFile)
{
    TFlameletPtr[curFile] = new OFstream(path+"/"+"TMaxFlamelet"+Foam::name(curFile));
}

