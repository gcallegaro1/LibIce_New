    Info << "max(T_) = " << max(T_) << endl;
    Info << "min(T_) = " << min(T_) << endl;

    volScalarField tR1
    (
        IOobject
        (
            "tR1",
            psiReactionThermo_.T().time().timeName(),
            psiReactionThermo_.T().db(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        psiReactionThermo_.T().mesh(),
        dimensionedScalar("zero", dimensionSet(0, -3, -1, 0, 1, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    volScalarField tR2
    (
        IOobject
        (
            "tR2",
            psiReactionThermo_.T().time().timeName(),
            psiReactionThermo_.T().db(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        psiReactionThermo_.T().mesh(),
        dimensionedScalar("zero", dimensionSet(0, -3, -1, 0, 1, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    volScalarField tR3
    (
        IOobject
        (
            "tR3",
            psiReactionThermo_.T().time().timeName(),
            psiReactionThermo_.T().db(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        psiReactionThermo_.T().mesh(),
        dimensionedScalar("zero", dimensionSet(0, -3, -1, 0, 1, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );


    volScalarField tR4
    (
        IOobject
        (
            "tR4",
            psiReactionThermo_.T().time().timeName(),
            psiReactionThermo_.T().db(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        psiReactionThermo_.T().mesh(),
        dimensionedScalar("zero", dimensionSet(0, -3, -1, 0, 1, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    volScalarField tR5
    (
        IOobject
        (
            "tR5",
            psiReactionThermo_.T().time().timeName(),
            psiReactionThermo_.T().db(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        psiReactionThermo_.T().mesh(),
        dimensionedScalar("zero", dimensionSet(0, -3, -1, 0, 1, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    volScalarField tR6
    (
        IOobject
        (
            "tR6",
            psiReactionThermo_.T().time().timeName(),
            psiReactionThermo_.T().db(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        psiReactionThermo_.T().mesh(),
        dimensionedScalar("zero", dimensionSet(0, -3, -1, 0, 1, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    volScalarField tR8
    (
        IOobject
        (
            "tR8",
            psiReactionThermo_.T().time().timeName(),
            psiReactionThermo_.T().db(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        psiReactionThermo_.T().mesh(),
        dimensionedScalar("zero", dimensionSet(0, -3, -1, 0, 0, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );


//    volScalarField Sp = mathematicalConstant::pi*sqr(Ds_*1e2)*Np_;

    scalarField Dp(fv_.size());

    forAll(Dp, celli)
    {
        scalar vp = fv_[celli]/(cNp_[celli]+SMALL);

//        Dp[celli] = min(25e-7, pow(6.0 * vp / mathematicalConstant::pi, 1.0/3.0));
        Dp[celli] = min(100e-7, pow(6.0 * vp / constant::mathematical::pi, 1.0/3.0));
        Dp[celli] = max(0.0, Dp[celli]);
    }

    Info << "max cFuel = " << max(cFuel.internalField()) << endl;
    Info << "min cFuel = " << min(cFuel.internalField()) << endl;

    Info << "max cO2 = " << max(cO2.internalField()) << endl;
    Info << "min cO2 = " << min(cO2.internalField()) << endl;

    Info << "max Dp  estimated = " << max(Dp)*1e7 << " nm" << endl;
    Info << "min Dp  estimated = " << min(Dp)*1e7 << " nm"<< endl;

    // total soot surface [cm2]
    scalarField Sp = constant::mathematical::pi*sqr(Dp)*cNp_.internalField();

    // computations of flameletFusco's reaction rates

    forAll(T_, celli)
    {
        tR1[celli] = 0.5*m_*R1_.reactionRate(T_[celli])*max(0.0, cFuel[celli]/1000.0);
        tR2[celli] = 0.5*m_*R2_.reactionRate(T_[celli])*max(0.0, cFuel[celli]/1000.0);
        tR3[celli] = R3_.reactionRate(T_[celli])*max(cO2[celli]/1000.0, 0.0)*cPR_[celli];
        tR4[celli] = R4_.reactionRate(T_[celli])*max(cO2[celli]/1000.0, 0.0)*cC2H2_[celli];
        tR5[celli] = R5_.reactionRate(T_[celli])*cPR_[celli];
        tR6[celli] = R6_.reactionRate(T_[celli])*pow(max(Sp[celli],SMALL),0.5)*cC2H2_[celli];
        tR8[celli] = kK_ * pow(T_[celli], 0.5) * pow(max(fv_[celli],SMALL),(1.0/6.0))*pow(max(cNp_[celli],SMALL),(11.0/6.0));
    }










