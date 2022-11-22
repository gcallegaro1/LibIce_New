{

    label inertIndex = -1;
    volScalarField Yt("Yt", 0.0*Y[0]);

    for (label i = 0; i < Y.size(); i++)
    {
        if (Y[i].name() != inertSpecie)
        {
            volScalarField& Yi = Y[i];

            solve
            (
                fvm::ddt(rho, Yi)
              + mvConvection->fvmDiv(phi, Yi)
              - fvm::laplacian(thermo.mu() + rSct * turbulence->mut(), Yi)
              ==
                dieselSpray.evaporationSource(i)
              + chemistry.RR(i),
                mesh.solver("Yi")
            );

            Yi.max(0.0);
            Yt += Yi;
        }
        else
        {
            inertIndex = i;
        }
    }

    Y[inertIndex] = scalar(1) - Yt;
    Y[inertIndex].max(0.0);
}
