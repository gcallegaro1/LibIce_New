// * * * * Write outputs of PRE-CHAMBER ENGINE configurations * * * * //

//- Update total pressure field pTot
forAll(pTot, celli)
{
    gasHThermoPhysics mixture = 0.0 * gasProperties[0];

    forAll(Y, i)
    {
        mixture += Y[i][celli] * gasProperties[i];
    }

    scalar gamma = mixture.Cp(p[celli], T[celli])/mixture.Cv(p[celli], T[celli]);

    scalar hTot = hs[celli] + 0.5*::sqr(mag(U[celli]));

    #ifdef _haNative
    scalar Ttot = mixture.THa(hTot, p[celli] , T[celli]);
    #else
    scalar Ttot = mixture.THs(hTot, p[celli] , T[celli]);
    #endif
    
    scalar pt = p[celli] * ::pow(Ttot/T[celli], gamma/(gamma-1.0));

    pTot[celli] = pt;
}

Info << "pTot = max(pTot) " << max(pTot).value() << ", min(pTot) = " << min(pTot).value() << endl;


//- Create "dummy" uniform field
volScalarField oneField
(
    IOobject
    (
        "one",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("one", dimless, 1.0),
    zeroGradientFvPatchScalarField::typeName
);


//- Create field to detect fully burnt mixture
scalar bThreshold = 1e-2;

volScalarField fullyBurntC = normalizedC;

forAll(fullyBurntC, celli)
{
    if(normalizedC[celli] < 1.0 - bThreshold)
    {
        fullyBurntC[celli] = 0.0;
    }
}


//- Calculate average static and total pressure in pre- and main-chambers
scalar preChamberPAv = chamberVolumeAverage(p, mesh, preChamberCells);
scalar preChamberPTotAv = chamberVolumeAverage(pTot, mesh, preChamberCells);

scalar mainChamberPAv = chamberVolumeAverage(p, mesh, chamberCells);
scalar mainChamberPTotAv = chamberVolumeAverage(pTot, mesh, chamberCells);


//- Calculate average temperature in pre- and main-chambers
scalar preChamberTAv = chamberVolumeAverage(T, mesh, preChamberCells);
scalar mainChamberTAv = chamberVolumeAverage(T, mesh, chamberCells);


//- Calculate average turbulent kinetic energy k in pre- and main-chambers
scalar preChamberkAv = chamberVolumeAverage(turbulence->k()(), mesh, preChamberCells);
scalar mainChamberkAv = chamberVolumeAverage(turbulence->k()(), mesh, chamberCells);


//- Calculate average turbulent kinetic energy dissipation rate epsilon in pre- and main-chambers
scalar preChamberEpsAv = chamberVolumeAverage(turbulence->epsilon()(), mesh, preChamberCells);
scalar mainChamberEpsAv = chamberVolumeAverage(turbulence->epsilon()(), mesh, chamberCells);


//- Calculate average turbulence intensity u' in pre- and main-chambers
scalar preChamberUPrAv = chamberVolumeAverage(sqrt(2.0/3.0*turbulence->k()()), mesh, preChamberCells);
scalar mainChamberUPrAv = chamberVolumeAverage(sqrt(2.0/3.0*turbulence->k()()), mesh, chamberCells);


//- Calculate total mass in pre- and main-chambers CFD domain
scalar preChamberMass = chamberMassIntegral(rho, oneField, mesh, preChamberCells);
scalar mainChamberMass = chamberMassIntegral(rho, oneField, mesh, chamberCells);


//- Calculate total Fuel1 and Fuel2 mass in pre- and main-chambers CFD domain
scalar preChamberFuel1Mass = chamberMassIntegral(rho, ZFuel1, mesh, preChamberCells);
scalar mainChamberFuel1Mass = chamberMassIntegral(rho, ZFuel1, mesh, chamberCells);

scalar preChamberFuel2Mass = chamberMassIntegral(rho, ZFuel2, mesh, preChamberCells);
scalar mainChamberFuel2Mass = chamberMassIntegral(rho, ZFuel2, mesh, chamberCells);


//- Calculate total volume of pre- and main-chambers CFD domain
scalar preChamberCFDVolume = chamberMassIntegral(oneField, oneField, mesh, preChamberCells);
scalar mainChamberCFDVolume = gSum(mesh.V()) - preChamberCFDVolume;


//- Calculate mass-averaged Z, ZFuel1 and ZFuel2 in pre- and main-chambers CFD domain
scalar zAvPre = chamberMassAverage(rho, Z, mesh, preChamberCells);
scalar zAvMain = chamberMassAverage(rho, Z, mesh, chamberCells);

scalar zFuel1AvPre = chamberMassAverage(rho, ZFuel1, mesh, preChamberCells);
scalar zFuel1AvMain = chamberMassAverage(rho, ZFuel1, mesh, chamberCells);

scalar zFuel2AvPre = chamberMassAverage(rho, ZFuel2, mesh, preChamberCells);
scalar zFuel2AvMain = chamberMassAverage(rho, ZFuel2, mesh, chamberCells);


//- Calculate mass-averaged global Eqvr in pre- and main-chambers
scalar eqvrAvPre = chamberMassAverage(rho, Eqvr, mesh, preChamberCells);
scalar eqvrAvMain = chamberMassAverage(rho, Eqvr, mesh, chamberCells);


//- Calculate total burnt mass in CFD domain and in fully-burnt mixture for pre- and main-chambers
scalar preChamberBurntMass = chamberMassIntegral(rho, normalizedC, mesh, preChamberCells);
scalar preChamberFullyBurntMass = chamberMassIntegral(rho, fullyBurntC, mesh, preChamberCells);

scalar mainChamberBurntMass = chamberMassIntegral(rho, normalizedC, mesh, chamberCells);
scalar mainChamberFullyBurntMass = chamberMassIntegral(rho, fullyBurntC, mesh, chamberCells);


//- Calculate burnt mass fraction in CFD domain and in fully-burnt mixture for pre- and main-chambers
scalar preChamberBurntFrac = chamberMassAverage(rho, normalizedC, mesh, preChamberCells);
scalar preChamberFullyBurntFrac = chamberMassAverage(rho, fullyBurntC, mesh, preChamberCells);

scalar mainChamberBurntFrac = chamberMassAverage(rho, normalizedC, mesh, chamberCells);
scalar mainChamberFullyBurntFrac = chamberMassAverage(rho, fullyBurntC, mesh, chamberCells);




//- Calculate average flame thickness in pre- and main-chambers
volScalarField deltaLTherm = (kappau/Cpu/rhou)/(Su+dimensionedScalar("smallSu", dimVelocity, SMALL));

scalar preChamberLFlameAv = chamberVolumeAverage(deltaLTherm, mesh, preChamberCells);
scalar mainChamberLFlameAv = chamberVolumeAverage(deltaLTherm, mesh, chamberCells);


//- Calculate average integral length scale in pre- and main-chambers
scalar preChamberLTurbAv = chamberVolumeAverage(lTurb, mesh, preChamberCells);
scalar mainChamberLTurbAv = chamberVolumeAverage(lTurb, mesh, chamberCells);


//- Calculate average Damkohler number in pre- and main-chambers
scalar preChamberDaAv = chamberVolumeAverage(Damkohler, mesh, preChamberCells);
scalar mainChamberDaAv = chamberVolumeAverage(Damkohler, mesh, chamberCells);


//- Calculate maximum normalized C value in main-chamber
scalar mainChamberMaxNormC = chamberMax(normalizedC, mesh, chamberCells);




//- Calculate maximum normalized C value in main-chamber when cT < cTTrans
scalar maxCChamber = 0;

forAll(chamberCells, cczi)
{
    label celli = chamberCells[cczi];
    if
    (
        cT[celli] < cTTrans
        &&
        normalizedC[celli] > maxCChamber
    )
    {
        maxCChamber = normalizedC[celli];
    }
}

reduce(maxCChamber, maxOp<scalar>());


//- Calculate jet penetrations
scalarList jetPenOut(jetPenetrations.size());
scalarList jetFlamePenOut(jetPenetrations.size());

forAll(jetPenetrations, kk)
{
    jetPenOut[kk] = jetPenetration(cT, ign.sites()[kk].location(), vector(0,0,-1), 1e-3);
    jetFlamePenOut[kk] = jetPenetration(cTF, ign.sites()[kk].location(), vector(0,0,-1), 1e-3);
}


//- Calculate flame penetrations
scalar flamePen = jetPenetration(normalizedC, ign.sites()[0].location(), vector(0,0,-1), 1e-3);


//- Calculate mass output for each species in pre- and main-chambers over the CFD domain
scalarList speciesCFDMassPreChamber(Y.size(), 0.0);
scalarList tracersCFDMassPreChamber(Ytracers.size(), 0.0);

scalarList speciesCFDMassMainChamber(Y.size(), 0.0);
scalarList tracersCFDMassMainChamber(Ytracers.size(), 0.0);

forAll(speciesCFDMassPreChamber, kk)
{
    speciesCFDMassPreChamber[kk] = chamberMassIntegral(rho, Y[kk], mesh, preChamberCells);
}

forAll(tracersCFDMassPreChamber, kk)
{
    tracersCFDMassPreChamber[kk] = chamberMassIntegral(rho, Ytracers[kk], mesh, preChamberCells);
}

forAll(speciesCFDMassMainChamber, kk)
{
    speciesCFDMassMainChamber[kk] = chamberMassIntegral(rho, Y[kk], mesh, chamberCells);
}

forAll(tracersCFDMassMainChamber, kk)
{
    tracersCFDMassMainChamber[kk] = chamberMassIntegral(rho, Ytracers[kk], mesh, chamberCells);
}




//- Write PRE- and MAIN-chambers outputs
if(Pstream::master() || !Pstream::parRun())
{
    //- Write PRE-chamber outputs
    
    pPreChamberAv << runTime.timeName() << "\t" << preChamberPAv << "\t" <<  preChamberPTotAv << endl;
    tPreChamberAv << runTime.timeName() << "\t" << preChamberTAv << endl;
    kPreChamberAv << runTime.timeName() << "\t" << preChamberkAv << endl;
    epsPreChamberAv << runTime.timeName() << "\t" << preChamberEpsAv << endl;
    upPreChamberAv << runTime.timeName() << "\t" << preChamberUPrAv << endl;
    burntMassPreChamberAv << runTime.timeName() << "\t" << preChamberBurntMass * nSectors << "\t" << preChamberFullyBurntMass * nSectors << endl;
    burntFracPreChamberAv << runTime.timeName() << "\t" << preChamberBurntFrac << "\t" << preChamberFullyBurntFrac << endl;
    massPreChamberAv << runTime.timeName() << "\t" << preChamberMass * nSectors << "\t" << preChamberFuel1Mass * nSectors << "\t" << preChamberFuel2Mass * nSectors << endl;
    volPreChamberAv << runTime.timeName() << "\t" << preChamberCFDVolume * nSectors << endl;

    ZPreChamberAv  << runTime.timeName() << "\t" << zAvPre << "\t" << min(5.0, eqvrAvPre) << "\t" << zFuel1AvPre << "\t" << zFuel2AvPre << endl;

    lTurbPreChamberAv << runTime.timeName() << "\t" << preChamberLTurbAv << endl;
    lflamePreChamberAv << runTime.timeName() << "\t" << preChamberLFlameAv << endl;
    DaPreChamberAv << runTime.timeName() << "\t" << preChamberDaAv << endl;
  
    //- Write total mass of each specie in PRE-chamber
    forAll(speciesTotMassPreChamber, kk)
    {
        *speciesTotMassPreChamber[kk] << runTime.timeName() << "\t" << speciesCFDMassPreChamber[kk] * nSectors << endl;
    }
    
    //- Write total mass of each specie tracer in PRE-chamber
    forAll(tracersTotMassPreChamber, kk)
    {
        *tracersTotMassPreChamber[kk] << runTime.timeName() << "\t" << tracersCFDMassPreChamber[kk] * nSectors << endl;
    }



    //- Write MAIN-chamber outputs

    pMainChamberAv << runTime.timeName() << "\t" << mainChamberPAv << "\t" << mainChamberPTotAv <<  endl;
    tMainChamberAv << runTime.timeName() << "\t" << mainChamberTAv << endl;
    kMainChamberAv << runTime.timeName() << "\t" << mainChamberkAv << endl;
    epsMainChamberAv << runTime.timeName() << "\t" << mainChamberEpsAv << endl;
    upMainChamberAv << runTime.timeName() << "\t" << mainChamberUPrAv << endl;
    burntMassMainChamberAv << runTime.timeName() << "\t" << mainChamberBurntMass * nSectors << "\t" << mainChamberFullyBurntMass * nSectors << endl;
    burntFracMainChamberAv << runTime.timeName() << "\t" << mainChamberBurntFrac << "\t" << mainChamberFullyBurntFrac << endl;
    massMainChamberAv << runTime.timeName() << "\t" << mainChamberMass * nSectors << "\t" << mainChamberFuel1Mass * nSectors << "\t" << mainChamberFuel2Mass * nSectors << endl;
    volMainChamberAv << runTime.timeName() << "\t" << mainChamberCFDVolume * nSectors << endl;

    ZMainChamberAv  << runTime.timeName() << "\t" << zAvMain << "\t" << min(5.0, eqvrAvMain) << "\t" << zFuel1AvMain << "\t" << zFuel2AvMain << endl;
    
    lTurbMainChamberAv << runTime.timeName() << "\t" << mainChamberLTurbAv << endl;
    lflameMainChamberAv << runTime.timeName() << "\t" << mainChamberLFlameAv << endl;
    DaMainChamberAv << runTime.timeName() << "\t" << mainChamberDaAv << endl;
    
    maxCMCOut << runTime.timeName() << "\t" << mainChamberMaxNormC << "\t" << maxCChamber << endl;
          
    //- Write total mass of each specie in MAIN-chamber
    forAll(speciesTotMassMainChamber, kk)
    {
        *speciesTotMassMainChamber[kk] << runTime.timeName() << "\t" << speciesCFDMassMainChamber[kk] * nSectors << endl;
    }
    
    //- Write total mass of each specie tracer in MAIN-chamber
    forAll(tracersTotMassMainChamber, kk)
    {
        *tracersTotMassMainChamber[kk] << runTime.timeName() << "\t" << tracersCFDMassMainChamber[kk] * nSectors << endl;
    }
    
    
    
    //- Write penetrations
    
    forAll(jetPenetrations, kk)
    {
        *jetPenetrations[kk] << runTime.timeName() << "\t" << jetPenOut[kk] << "\t" << jetFlamePenOut[kk] << endl;
    }
       
    flamePenetration << runTime.timeName() << "\t" << flamePen << endl;
       
}

