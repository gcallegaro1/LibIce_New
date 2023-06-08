Info << "Setting axial velocity due to piston motion" << endl;
{
    scalar pistonVel = runTime.pistonSpeed().value();
    
    forAll(mesh.C(), celli)
    {
        scalar Uz = 0.0;
        
        scalar curZ = mesh.C()[celli].z();
        
        if
            (
                curZ < maxZLiner
                &&
                curZ >= maxZPiston
            )
            {
                Uz = (1.0-(curZ - maxZPiston)/(maxZLiner - maxZPiston)) * pistonVel;
            }
            
            if(curZ <= maxZPiston)
            {
                Uz = pistonVel;
            }
            
            Upist[celli] += vector(0, 0, Uz);
    }
    
    /*
     *  NON FINITO DI IMPLEMENTARE
     * 
    Info << "Correcting pressure field to match velocity gradient" << endl;
    
    Info<< nl << "Reading thermophysicalProperties" << endl;
    
    autoPtr<psiReactionThermo> pThermo
    (
        psiReactionThermo::New(mesh)
    );
    
    psiReactionThermo& thermo = pThermo();
    
    volScalarField p = thermo.p();
    volScalarField rho = thermo.rho();
    
    scalar pMean = p.weightedAverage(mesh.V()).value();
    scalar rhoMean = rho.weightedAverage(mesh.V()).value();
    
    Info << "pMean = " << pMean << endl;
    Info << "rhoMean = " << rhoMean << endl;
    
    volScalarField pPist
    (
        IOobject
        (
            "pPist",
         runTime.timeName(),
         mesh,
         IOobject::NO_READ,
         IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("pMean", dimensionSet(1, -1, -2, 0, 0, 0, 0), pMean),
        zeroGradientFvPatchScalarField::typeName
    );
    
    volScalarField rhoPist
    (
        IOobject
        (
            "rhoPist",
         runTime.timeName(),
         mesh,
         IOobject::NO_READ,
         IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("pMean", dimensionSet(1, -3, 0, 0, 0, 0, 0), rhoMean),
        zeroGradientFvPatchScalarField::typeName
    );
    
    dimensionedScalar uPist(runTime.pistonSpeed());
    dimensionedScalar accPist("accPist", dimensionSet(0, 1, -2, 0, 0, 0, 0), 0.0);
    {
        scalar dPistNext(
                            runTime.pistonPosition(runTime.theta()) -
                            runTime.pistonPosition(runTime.theta() + runTime.deltaTheta())
                        );
        
        dimensionedScalar uPistNext("uPistNext", dimVelocity, dPistNext/(runTime.deltaT().value() + VSMALL)); 
        
        accPist = ((uPistNext - uPist)/runTime.deltaT());
    }
    
    volVectorField pGrad = -rhoPist*(fvc::div(Upist, "div(U)") + accPist/uPist)*Upist;
    
    fvScalarMatrix pEqn
    (
        fvm::laplacian(pPist)
        ==
        fvc::div(pGrad)
    );
    
    fvOptions.constrain(pEqn);
    pEqn.solve(mesh.solver(p.select(pimple.finalInnerIter())));
    
    */
    
}
