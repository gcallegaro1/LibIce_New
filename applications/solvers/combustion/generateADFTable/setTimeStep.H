scalar minTimeStep = GREAT;
scalarField tauIdZ(zInterval.size(), 0);

volScalarField homT
(
    IOobject
    (
        "homT",
        runTime.timeName(),
        mesh
    ),
    mesh,
    dimensionedScalar("tempVal", dimTemperature, tInterval[it]),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField homP
(
    IOobject
    (
        "homP",
        runTime.timeName(),
        mesh
    ),
    mesh,
    dimensionedScalar("press", dimPressure, pInterval[ip]),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField homRho
(
    IOobject
    (
        "homRho",
        runTime.timeName(),
        mesh
    ),
    mesh,
    dimensionedScalar("dens", dimDensity, 1.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField homSh
(
    IOobject
    (
        "homSh",
        runTime.timeName(),
        mesh
    ),
    mesh,
    dimensionedScalar("hrr", dimEnergy/dimMass/dimTime, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

PtrList<volScalarField> homY(Y.size());
forAll(homY, ns)
{
    homY.set
    (
        ns,
        new volScalarField
        (
            IOobject
            (
                "hom"+Y[ns].name(),
                runTime.timeName(),
                mesh
            ),
            mesh,
            dimensionedScalar("zero", dimless, 0.0),
            zeroGradientFvPatchScalarField::typeName
        )
    );
}

PtrList<volScalarField> homYoutput(fLibrary->outputSpecies().size());
forAll(homYoutput, ns)
{
    homYoutput.set
    (
        ns,
        new volScalarField
        (
            IOobject
            (
                "hom"+fLibrary->outputSpecies()[ns],
                runTime.timeName(),
                mesh
            ),
            mesh,
            dimensionedScalar("zero", dimless, 0.0),
            zeroGradientFvPatchScalarField::typeName
        )
    );
}

volScalarField homZ
(
    IOobject
    (
        "homZ",
        runTime.timeName(),
        mesh
    ),
    mesh,
    dimensionedScalar("mixFrac", dimless, zInterval[0]),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField homC
(
    IOobject
    (
        "homC",
        runTime.timeName(),
        mesh
    ),
    mesh,
    dimensionedScalar("progVar", dimless, interpolatedC[0]),
    zeroGradientFvPatchScalarField::typeName
);

forAll(zInterval, zi)
{
    homZ[0] = zInterval[zi];
    
//     Info << "before cMax" << endl;
    volScalarField maxProgVar = fLibrary->cMax
    (
        1e-6,
        homZ,
        0.0*homZ,
        homC,
        0.0*homC,
        0.0*Chi,
        homT,
        homP,
        homSh
    );
//     Info << "before c0" << endl;
    volScalarField minProgVar = fLibrary->c0
    (
        1e-6,
        homZ,
        0.0*homZ,
        homC,
        0.0*homC,
        0.0*Chi,
        homT,
        homP,
        homSh
    );
    
    
    /*
    
    for(label ic = 1; ic < interpolatedC.size(); ic++)
    {
        Info << "computing pv source for z = " << zInterval[zi] << ", c = " << interpolatedC[ic] << endl;
    
        homC[0] = interpolatedC[ic];
        
        volScalarField pvSource = fLibrary->pvSource
        (
            1e-8,
            homZ,
            0.0*homZ,
            homC,
            0.0*homC,
            0.0*Chi,
            homT,
            homP,
            homRho,
            homY,
            0.0*thermo.he(),
            homSh
        );


        if
        (
            (maxProgVar[0] - minProgVar[0]) > SMALL
            &&
            pvSource[0] > SMALL
        )
        {
            scalar curDtChem = interpolatedC[ic]/(pvSource[0]/(maxProgVar[0] - minProgVar[0]));
            if(curDtChem < minTimeStep)
            {
                minTimeStep = curDtChem;
            }
            tauIdZ[zi] += (interpolatedC[ic]-interpolatedC[ic-1])/(pvSource[0]/(maxProgVar[0] - minProgVar[0]));

        }
    }*/
    
    
Info << "before ignDly" << endl;
        volScalarField tauDly = fLibrary->ignDly
        (
            1e-8,
            homZ,
            0.0*homZ,
            homC,
            0.0*homC,
            0.0*Chi,
            homT,
            homP,
            homSh
        );
            
        tauIdZ[zi]  = tauDly[0];
    
}

Info << "current chemical time is " << minTimeStep << endl;
forAll(zInterval, iz)
{
    Info << "ignition delay for Z = " << zInterval[iz] << ", t = " << tauIdZ[iz] << endl;
}

forAll(tauIdZ, iz)
{
    if(tauIdZ[iz] < SMALL)
    {
       tauIdZ[iz] = GREAT;
    }
}

