tmp<fv::convectionScheme<scalar>> mvConvection
(
    fv::convectionScheme<scalar>::New
    (
        mesh,
        fields,
        phi,
        mesh.divScheme("div(phi,Yi_h)")
    )
);



{

    volScalarField Yt(0.0*Y[0]);

    forAll(Y, i)
    {
        if(Y[i].name() == "air")
        {

            scalar dm =  fvc::domainIntegrate(gasExchange->sYi()[i]).value()*runTime.deltaTValue();

            if(dm > 0)
            {
                pumpAirMass += dm;
            }
            
            Info << "pumpAirMass = " << pumpAirMass << endl; 
        }

        if (i != inertIndex && composition.active(i))
        {
            volScalarField RR
            (
                IOobject
                (
                    "RR",
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar("zero", dimDensity/dimTime, 0.0),
                zeroGradientFvPatchScalarField::typeName
            );
            
            if(Y[i].name() == "fuel")
            {
                RR = heatReleaseComb->rrFuel();
            }

            if(Y[i].name() == "air")
            {
                RR = heatReleaseComb->rrAir();
                               
            }
        
            if(Y[i].name() == "burntProducts")
            {
                RR = heatReleaseComb->rrProducts();
            }
        
        
            volScalarField& Yi = Y[i];

            fvScalarMatrix YEqn
            (
                fvm::ddt(rho, Yi)
              + mvConvection->fvmDiv(phi, Yi)
              - fvm::laplacian(turbulence->muEff(), Yi)
             ==
                fvOptions(rho, Yi)
                #ifdef _withSpray
              +  parcels.SYi(i, Yi)
                #endif
              + gasExchange->sYi()[i]
              + RR
            );

            YEqn.relax();

            fvOptions.constrain(YEqn);

            YEqn.solve("Yi");

            fvOptions.correct(Yi);

            Yi.max(0.0);
            Yt += Yi;
        }
    }

    Y[inertIndex] = scalar(1) - Yt;
    Y[inertIndex].max(0.0);
}
