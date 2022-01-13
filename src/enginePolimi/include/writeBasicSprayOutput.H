sp90 <<  runTime.timeName() << "\t" << parcels.penetration(0.95) << endl;
sp95 <<  runTime.timeName() << "\t" << parcels.penetration(0.95) << endl;
sp97 <<  runTime.timeName() << "\t" << parcels.penetration(0.97) << endl;
sp99 <<  runTime.timeName() << "\t" << parcels.penetration(0.99) << endl;
sp999 <<  runTime.timeName() << "\t" << parcels.penetration(0.9999) << endl;

spVap1 << runTime.timeName() << "\t" << parcels.vaporPenetration(Z, 1e-3) << endl;
spVap2 << runTime.timeName() << "\t" << parcels.vaporPenetration(Z, 1e-2) << endl;
spVap3 << runTime.timeName() << "\t" << parcels.vaporPenetration(Z, 1e-4) << endl;
spVap4 << runTime.timeName() << "\t" << parcels.vaporPenetration(Z, 1e-1) << endl;

smdout <<  runTime.timeName() << "\t" << parcels.Dij(3,2)*1e6 << endl;


vector gasMom = fvc::domainIntegrate(rho*U).value();

/*
volVectorField SMomSpray
(
    IOobject
    (
        "SMomSpray",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector("zero", dimVelocity*dimDensity/dimTime, vector::zero),
    zeroGradientFvPatchScalarField::typeName
);

forAll(SMomSpray, celli)
{
    SMomSpray[celli] = parcels.UTrans()[celli]/mesh.V()[celli];
}
*/

vector sourceSpray = sum(parcels.UTrans()).value();



vector linearMom = parcels.linearMomentumOfSystem();
reduce(linearMom, sumOp<vector>());

    sprayMomSummary << runTime.timeName() << "\t" 
    << parcels.injectors()[0].momentumInjected() << "\t" 
    << linearMom << "\t" 
    << gasMom  << "\t" 
    << linearMom + gasMom  << "\t" 
    << parcels.injectors()[0].momentumInjected() - linearMom - gasMom  << "\t"
    << sourceSpray << "\t"
    << endl;

    sprayMomSummaryX << runTime.timeName() << "\t" 
    << parcels.injectors()[0].momentumInjected().x() << "\t" 
    << linearMom.x() << "\t" 
    << gasMom.x()  << "\t" 
    << linearMom.x() + gasMom.x()  << "\t" 
    << parcels.injectors()[0].momentumInjected().x() - linearMom.x() - gasMom.x()  << "\t"
    << sourceSpray.x() << "\t"
    << endl;

    sprayMomSummaryZ << runTime.timeName() << "\t" 
    << parcels.injectors()[0].momentumInjected().z() << "\t" 
    << linearMom.z() << "\t" 
    << gasMom.z()  << "\t" 
    << linearMom.z() + gasMom.z()  << "\t" 
    << parcels.injectors()[0].momentumInjected().z() - linearMom.z() - gasMom.z()  << "\t"
    << sourceSpray.z() << "\t"
    << endl;

