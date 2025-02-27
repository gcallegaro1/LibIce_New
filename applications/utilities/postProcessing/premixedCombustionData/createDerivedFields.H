//* * * * Creating derived fields

//- Remove unphysical values from fields
volScalarField kappauLim = kappau;
volScalarField CpuLim = Cpu;
volScalarField rhouLim = rhou;
volScalarField muuLim = muu;

//- Limit values to VSMALL
forAll(kappauLim, celli)
{
    kappauLim[celli] = max(kappau[celli], VSMALL);
    CpuLim[celli] = max(Cpu[celli], VSMALL);
    rhouLim[celli] = max(rhou[celli], VSMALL);
    muuLim[celli] = max(muu[celli], VSMALL);
}

kappauLim.correctBoundaryConditions();
CpuLim.correctBoundaryConditions();
rhouLim.correctBoundaryConditions();
muuLim.correctBoundaryConditions();


//- Turbulence intensity
Info<< "Create turbulence intensity uprime \n" << endl;
volScalarField uprime
(
    IOobject
    (
        "uprimePCD",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("uprimePCD", dimensionSet(0, 1, -1, 0, 0, 0, 0), 0.0),
    zeroGradientFvPatchScalarField::typeName
);

uprime = sqrt((2.0/3.0)*turbulence->k());
uprime.correctBoundaryConditions();

uprime.write();



//- Limited laminar flame speed
Info<< "Create limited (no negative values) laminar flame speed SuLim \n" << endl;
volScalarField SuLimit
(
    IOobject
    (
        "SuLimitPCD",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("SuLimitPCD", dimensionSet(0, 1, -1, 0, 0, 0, 0), 0.0),
    zeroGradientFvPatchScalarField::typeName
);

SuLimit = Su;

Switch limitSuWithEqvr(false);
scalar EqvrForSuLimiting = 0;
if(combustionProperties.found("EqvrForSuLimiting"))
{
    limitSuWithEqvr = Switch(true);
    EqvrForSuLimiting = readScalar(combustionProperties.lookup("EqvrForSuLimiting"));
    Info<< "Laminar flame speed SuLim further limited for Eqvr lower than " << EqvrForSuLimiting << "\n" << endl;
}

//- Limit Su to VSMALL values + limit Su for low Eqvr
forAll(SuLimit, celli)
{
     
    SuLimit[celli] = max(Su[celli], 1e-5);
    
    if(limitSuWithEqvr)
    {
        if(Eqvr[celli] < EqvrForSuLimiting)
        {
            SuLimit[celli] = 1e-5;
        }
    }
  
}

forAll(SuLimit.mesh().boundary(), patchi)
{
    forAll(SuLimit.mesh().boundary()[patchi], facei)
    {
        SuLimit.boundaryFieldRef()[patchi][facei] =  max(Su.boundaryFieldRef()[patchi][facei], 1e-5);
  
        if(limitSuWithEqvr)
    	{
        	if(Eqvr.boundaryFieldRef()[patchi][facei] < EqvrForSuLimiting)
        	{
            	SuLimit.boundaryFieldRef()[patchi][facei] =  1e-5;
        	}
    	}
    }
}

SuLimit.correctBoundaryConditions();
SuLimit.write();



//- Integral length scale
Info<< "Create integral length scale lt \n" << endl;
volScalarField lt
(
    IOobject
    (
        "ltPCD",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("ltPCD", dimensionSet(0, 1, 0, 0, 0, 0, 0), 0.0),
    zeroGradientFvPatchScalarField::typeName
);

lt = ::pow(0.09, 0.75) * pow(turbulence->k(), 1.5)/(turbulence->epsilon());

lt.correctBoundaryConditions();
lt.write();



//- Thermal flame thickness
Info<< "Create thermal flame thickness deltaLTherm \n" << endl;
volScalarField deltaLTherm
(
    IOobject
    (
        "deltaLThermPCD",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("deltaLThermPCD", dimensionSet(0, 1, 0, 0, 0, 0, 0), 0.0),
    zeroGradientFvPatchScalarField::typeName
);

deltaLTherm = (kappauLim/CpuLim/rhouLim)/SuLimit;

//- Limit deltaLTherm to VSMALL values
forAll(deltaLTherm, celli)
{
    deltaLTherm[celli] = max(deltaLTherm[celli], VSMALL);
}

deltaLTherm.correctBoundaryConditions();
deltaLTherm.write();



//- Flame thickness according to Gulder definition
Info<< "Create Gulder flame thickness deltaL0 \n" << endl;
volScalarField deltaL0
(
    IOobject
    (
        "deltaL0PCD",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("deltaL0PCD", dimensionSet(0, 1, 0, 0, 0, 0, 0), 0.0),
    zeroGradientFvPatchScalarField::typeName
);

deltaL0 = (muuLim/rhouLim)/SuLimit;   // consistent with Gulder

//- Limit deltaL0 to VSMALL values
forAll(deltaL0, celli)
{
    deltaL0[celli] = max(deltaL0[celli], VSMALL);
}

deltaL0.correctBoundaryConditions();
deltaL0.write();



//- uprime / SuLimit
Info<< "Create uprimeOverSuLimit field \n" << endl;
volScalarField uprimeOverSuLimit
(
    IOobject
    (
        "uprimeOverSuLimitPCD",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("uprimeOverSuLimitPCD", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

uprimeOverSuLimit = uprime/SuLimit;

uprimeOverSuLimit.write();



//- lt / deltaLTherm
Info<< "Create ltOverDeltaLTherm field \n" << endl;
volScalarField ltOverDeltaLTherm
(
    IOobject
    (
        "ltOverDeltaLThermPCD",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("ltOverDeltaLThermPCD", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

ltOverDeltaLTherm = lt/deltaLTherm;

ltOverDeltaLTherm.write();



//- lt / deltaL0
Info<< "Create ltOverDeltaL0 field \n" << endl;
volScalarField ltOverDeltaL0
(
    IOobject
    (
        "ltOverDeltaL0PCD",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("ltOverDeltaL0PCD", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

ltOverDeltaL0 = lt/deltaL0;

ltOverDeltaL0.write();






