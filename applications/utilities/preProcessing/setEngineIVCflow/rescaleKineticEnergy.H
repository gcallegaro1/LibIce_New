//Need to try different aproaches (kindetic energy by now, maybe angular momentum)
//Scaling to match the tumble ratio makes no sense because non-initialized points 
//drag down a lot the actual value, while computing it only on the initialized points
// gives the imposed onen thus not requiring scaling.

if (rescaleKineticEnergy)
{
    Info << "Rescaling flow field to match the required kinetic energy input:"
    << endl;
    
    //scalar integralNumerator(0);
    //scalar integralDenominator(0);
    scalar kinEnTot(0);
    scalar totVol(0);
    scalar sumU(0);
    scalar maxZ(0);
    scalar minZ(0);
    
    forAll(mesh.C(), celli)
    {
        vector c = mesh.C()[celli] - swirlCenter;
        scalar r = ::pow(sqr(c & xT) + sqr(c & yT), 0.5);
        scalar z = c & zT;
        if ((r <= cylinderRadius))
        {
            //integralNumerator += (-(c & xT)*(U[celli] & yT) + 
            //                     (c & yT)*(U[celli] & xT)) * mesh.V()[celli];
            //integralDenominator += sqr(r) * mesh.V()[celli];
            kinEnTot += 0.5 * mesh.V()[celli] * sqr(mag(U[celli]));
            sumU += mesh.V()[celli] * mag(U[celli]);
            totVol += mesh.V()[celli];
        }
        maxZ = max(z, maxZ);
        minZ = min(z, minZ);
    }
    scalar Umean = sumU / totVol;
    //dimensionedScalar newSwirlRPMratio = integralNumerator / (integralDenominator * 
    //                         (rpm/60.0*2.0*constant::mathematical::pi).value() + SMALL);
    
    //Info << "Swirl/tumble ratio before rescaling is " << newSwirlRPMratio.value() << endl;
    Info << "Kinetic energy before scaling is " << kinEnTot << endl;
    
    //scalar scalingRatio = (swirlRPMRatio / newSwirlRPMratio).value();
    scalar scalingRatio = (0.5 * sqr(Umean) * (maxZ - minZ)* sqr(cylinderRadius) * constant::mathematical::pi) / kinEnTot;
    
    //integralNumerator = 0;
    //integralDenominator = 0;
    kinEnTot = 0;
    forAll(mesh.C(), celli)
    {
        U[celli] = U[celli] * scalingRatio;
        
        vector c = mesh.C()[celli] - swirlCenter;
        scalar r = ::pow(sqr(c & xT) + sqr(c & yT), 0.5);
        
        if ((r <= cylinderRadius))
        {
            //integralNumerator += (-(c & xT)*(U[celli] & yT) + 
            //                       (c & yT)*(U[celli] & xT)) * mesh.V()[celli];
            //integralDenominator += sqr(r) * mesh.V()[celli];
            kinEnTot += 0.5 * mesh.V()[celli] * sqr(mag(U[celli]));
        }
    }
    
    //newSwirlRPMratio = integralNumerator / (integralDenominator * 
    //                   (rpm/60.0*2.0*constant::mathematical::pi).value() + SMALL);
    
    //Info << "Swirl/tumble ratio after rescaling is " << newSwirlRPMratio.value() << endl;
    Info << "Kinetic energy after scaling is " << kinEnTot << endl;
}
