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

forAll(Y, i)
{
    Info << "PRE max " << Y[i].name() <<  " POST = " << max(Y[i]).value() << ", min " << Y[i].name() << "  POST = " << min(Y[i]).value() << ", mass = " << fvc::domainIntegrate(rho*Y[i]).value() << endl;
}

forAll(Y, i)
{
    Y[i].correctBoundaryConditions(); 
}   


forAll(Y, i)
{
    Info << "BC Corr max " << Y[i].name() <<  " POST = " << max(Y[i]).value() << ", min " << Y[i].name() << "  POST = " << min(Y[i]).value() << ", mass = " << fvc::domainIntegrate(rho*Y[i]).value() << endl;
}

{
    volScalarField Yt(0.0*Y[0]);
    forAll(Y, i)
    {

        if (i != inertIndex && composition.active(i))
        {
            volScalarField& Yi = Y[i];
            Yt += Yi;
        }
    }
        
    volScalarField YinertTmp("YinertTmp", 0.0*Y[inertIndex]);
    
    YinertTmp = scalar(1) - Yt;
    YinertTmp.max(0.0);

    Info << "YinertTmp = " << max(YinertTmp).value() << ", min , POST = " << min(YinertTmp).value() << ", mass = " << fvc::domainIntegrate(rho*YinertTmp).value() << endl;

}

{

    volScalarField Yt(0.0*Y[0]);

    forAll(Y, i)
    {
        if (i != inertIndex && composition.active(i))
        {
            volScalarField& Yi = Y[i];

            const volScalarField::Internal& Yii = Yi.internalField();
            
            //Info << "max " << Yi.name() <<  " PRE = " << max(Yii) << ", min " << Yi.name() << "  PRE = " << min(Yii) << ", mass = " << fvc::domainIntegrate(rho*Yii).value() << endl;
            
            if(includeSctIntoYEqn)
            {
                fvScalarMatrix YEqn
                (
                    fvm::ddt(rho, Yi)
                  + mvConvection->fvmDiv(phi, Yi)
                  - fvm::laplacian((thermo.mu()+rSct * turbulence->mut()), Yi)
                 ==
                    fvOptions(rho, Yi)
                    #ifdef _withSpray
                  +  parcels.SYi(i, Yi)
                    #endif
                );

                YEqn.relax();

                fvOptions.constrain(YEqn);

                YEqn.solve("Yi");

                fvOptions.correct(Yi);

                Yi.max(0.0);
                Yt += Yi;
            }
            else
            {
                //- Maintained ONLY for consistency with previous simulations, but it should be
                //  deprecated !!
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
                );

                YEqn.relax();

                fvOptions.constrain(YEqn);

                YEqn.solve("Yi");

                fvOptions.correct(Yi);

                Yi.max(0.0);
                Yt += Yi;
            }

            //Info << "max " << Yi.name() <<  " POST = " << max(Yii) << ", min " << Yi.name() << "  POST = " << min(Yii) << ", mass = " << fvc::domainIntegrate(rho*Yii).value() << endl;

        }
    }

    Y[inertIndex] = scalar(1) - Yt;
    Y[inertIndex].max(0.0);
}

forAll(Y, i)
{
    Info << "max " << Y[i].name() <<  " POST = " << max(Y[i]).value() << ", min " << Y[i].name() << "  POST = " << min(Y[i]).value() << ", mass = " << fvc::domainIntegrate(rho*Y[i]).value() << endl;
}

forAll(Y, i)
{
    Y[i].correctBoundaryConditions(); 
}   

