 {

    volScalarField Yt(0.0*Y[0]);

    forAll(Y, i)
    {
        if (i != inertIndex && composition.active(i))
        {

            volScalarField& Yi = Ytracers[i];

            fvScalarMatrix YEqn
            (
                fvm::ddt(rho, Yi)
              + mvConvection->fvmDiv(phi, Yi)
              - fvm::laplacian(turbulence->muEff(), Yi)
             ==
                fvOptions(rho, Yi)
              + gasExchange->sYti()[i]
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
    }

    Ytracers[inertIndex] = scalar(1) - Yt;
    Ytracers[inertIndex].max(0.0);
}

