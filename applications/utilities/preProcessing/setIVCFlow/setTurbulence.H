// Setting turbulence variables
{
    Info << "Setting turbulence fields." << endl;

    // Create fields
    volScalarField k
    (
        IOobject
        (
            "k",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimensionSet(0, 2, -2, 0, 0, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );
    
    volScalarField epsilon
    (
        IOobject
        (
            "epsilon",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
     mesh,
     dimensionedScalar("zero", dimensionSet(0, 2, -3, 0, 0, 0, 0), 0.0),
     zeroGradientFvPatchScalarField::typeName
    );
    
    volScalarField omega
    (
        IOobject
        (
            "omega",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
     mesh,
     dimensionedScalar("zero", dimensionSet(0, 0, -2, 0, 0, 0, 0), 0.0),
     zeroGradientFvPatchScalarField::typeName
    );

    // Setting turbulence
    scalar Cup = turbulenceDict.lookup<scalar>("Cup");
    scalar CL = turbulenceDict.lookup<scalar>("CL");

    scalar Umean{};
    scalar up{};
    if (turbulenceDict.lookup<Switch>("upFromMeanFlowSpeed"))
    {
        Info << "Setting turbulence with respect to mean flow speed" << endl;
        // Computing mean flow speed
        {
            scalar Vtot(0.0);
            
            forAll(U, celli)
            {
                Umean += ::mag(U[celli]) * mesh.V()[celli];
                Vtot += mesh.V()[celli];
            }
            
            Umean /= Vtot;
        }
    }
    else
    {
        Info << "Setting turbulence with respect to mean piston speed" << endl;
        Umean = 2.0 * stroke.value() * rpm.value() / 60.0;
    }
    up = Cup * Umean;

    scalar Cmu75 = ::pow(0.09, .75);
    scalar kMean = 1.5 * ::sqr(up);
    scalar epsMean = Cmu75 * ::pow(kMean, 1.5)/(CL * bore.value());
    scalar omegaMean = epsMean/(0.09 * (kMean + SMALL));
    
    Info << "Turbulence parameters:" << nl
    << "    Cup (u'/Umean): " << Cup << nl
    << "    CL (Li/bore): " << CL << nl
    << "    Umean: " << Umean << " [m/s]" << nl
    << "    u': " << up << " [m/s]" << nl
    << "    Li = " << (CL * bore.value()) << " [m]" << nl
    << "    k = " << kMean << " [m^2/s^2]" << nl
    << "    epsilon = " << epsMean << " [m^2/s^3]" << nl
    << "    omega = " << omegaMean << " [s^-2]" << endl << endl;

    forAll(k, celli)
    {
        k[celli] = kMean;
        epsilon[celli] = epsMean;
        omega[celli] = epsMean/(0.09*(kMean + SMALL));
    }
    
    k.write();
    epsilon.write();
    omega.write();
}
