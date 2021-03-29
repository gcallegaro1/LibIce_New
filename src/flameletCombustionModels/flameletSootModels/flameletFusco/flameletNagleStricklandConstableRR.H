    
    scalarField kA(T_.size(), 0.0);
    scalarField kB(T_.size(), 0.0);
    scalarField kT(T_.size(), 0.0);
    scalarField kZ(T_.size(), 0.0);
    
    forAll(kA, celli)
    {
        kA[celli] = Ra_.reactionRate(T_[celli]);
        kB[celli] = Rb_.reactionRate(T_[celli]);
        kT[celli] = Rt_.reactionRate(T_[celli]);
        kZ[celli] = Rz_.reactionRate(T_[celli]);
    }    
    
    scalarField x = 1.0/(1.0+(kT/(kB*max(pO2, dimensionedScalar("small", pO2.dimensions(),SMALL)))));
    
    scalarField Rtot = (kA*pO2/(1.0+kZ*pO2))*x + kB*pO2*(1.0-x);
    
    volScalarField tR7
    (
        IOobject
        (
            "tR7",
            psiReactionThermo_.T().time().timeName(),
            psiReactionThermo_.T().db(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        psiReactionThermo_.T().mesh(),
        dimensionedScalar("zero", dimensionSet(0, -3, -1, 0, 1, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );
    
    forAll(T_, celli)
    {
//        tR7[celli] = 720./(rhoSoot_.value()*Ds_)*Rtot[celli]*(soot_[celli]*rho_.mesh().V()[celli]*rho_[celli]);
//        tR7[celli] = tR7[celli] * rho_[celli]/rhoSoot_.value();
    
//        tR7[celli] = Sp[celli]*Rtot[celli]/Na_.value();

//        tR7[celli] = Sp[celli]*Rtot[celli]/rho_.mesh().V()[celli];
//        tR7[celli] = 1e-3*Sp[celli]*Rtot[celli]*mwC_.value()/(rhoSoot_.value()*rho_.mesh().V()[celli]);

//        scalar sSoot = rho_[celli] * soot_[celli] * rho_.mesh().V()[celli] / rhoSoot_.value() * 1e4 * 6.0 / Ds_;
//        scalar sSoot = rho_[celli] * soot_[celli]  / rhoSoot_.value() * 1e4 * 6.0 / Ds_;
        tR7[celli] = Sp[celli]*Rtot[celli]; // [mol_soot/(cm3 s)]
//	tR7[celli] = tR7[celli]/(rho_.mesh().V()[celli]*1e6); // [mol_soot/cm3s]

    }

