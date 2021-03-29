    // calculate gamma*n

    PtrList<volScalarField> Ni(psiReactionThermo_.composition().Y().size());

    label precursorIndex = -1;
    label O2Index = -1;
    label OHIndex = -1;

/*    volScalarField Ntot
    (
        IOobject
        (
            "Ntot",
            psiReactionThermo_.T().time().timeName(),
            psiReactionThermo_.T().db(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        psiReactionThermo_.T().mesh(),
        dimensionedScalar("molFrac", dimensionSet(-1, 0, 0, 0, 1, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );
*/
    
    forAll(Ni, i)
    {

        if(psiReactionThermo_.composition().Y()[i].name() == precursor_)
        {
            precursorIndex = i;
        }
        if(psiReactionThermo_.composition().Y()[i].name() == "O2")
        {
            O2Index = i;
        }
        if(psiReactionThermo_.composition().Y()[i].name() == "OH")
        {
            OHIndex = i;
        }

        Ni.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    "Ni" + Foam::name(i),
                    psiReactionThermo_.T().mesh().time().timeName(),
                    psiReactionThermo_.T().mesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                psiReactionThermo_.composition().Y()[i] /
                dimensionedScalar("mw" + Foam::name(i),dimensionSet(1, 0, 0, 0, -1, 0, 0), gasProperties_[i].W())
            )
        );

//        Ntot += Ni[i];

    }


    dimensionedScalar mwprecursor_ = dimensionedScalar("mw" + Foam::name(precursorIndex),dimensionSet(1, 0, 0, 0, -1, 0, 0), gasProperties_[precursorIndex].W());

    Info << "mwprecursor = " << mwprecursor_ << endl;

    //volScalarField Xc = Ni[precursorIndex]/Ntot;
    volScalarField cprecursor = psiReactionThermo_.rho()*psiReactionThermo_.composition().Y(precursorIndex)/mwprecursor_;
    volScalarField cO2 = psiReactionThermo_.rho()*psiReactionThermo_.composition().Y(O2Index)/mwO2_;
    volScalarField cOH = psiReactionThermo_.rho()*psiReactionThermo_.composition().Y(OHIndex)/mwOH_;

    
    volScalarField R1 = A1_ * exp(-T1_/T_) * cprecursor * Ms_;

    volScalarField R2 = A2_ * exp(-T2_/T_) * cprecursor * Ms_ * pow(constant::mathematical::pi * Na_, 1.0/6.0) * pow(6.0/rhos_, 1.0/3.0);

    volScalarField R3 = A3_ * pow(T_, b3_) * exp(-T3_/T_) * cO2 * Ms_ * pow(constant::mathematical::pi * Na_, 1.0/3.0) * pow(6.0/rhos_, 2.0/3.0);

    volScalarField R6 = A6_ * pow(T_, b6_) * cOH * Ms_ * pow(constant::mathematical::pi * Na_, 1.0/3.0) * pow(6.0/rhos_, 2.0/3.0);
   
    volScalarField R4 = 2.0/Cmin_ * R1/Ms_;
    
    volScalarField R5 = 2.0 * Ca_ * pow(Na_, 1.0/3.0) * pow(6.0/(rhos_ * constant::mathematical::pi), 1.0/6.0) * pow(6.0 * RR_ * T_/rhos_, 0.5);

//    volScalarField pOH = cOH*T_*RR_;

/*    volScalarField sootOxRate
    (
        IOobject
        (
            "sootOxRate",
            psiReactionThermo_.T().time().timeName(),
            psiReactionThermo_.T().db(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        psiReactionThermo_.T().mesh(),
        dimensionedScalar("RRsootOx", dimensionSet(1, -2, -1, 0, 0, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    forAll(sootOxRate, celli)
    {
        sootOxRate[celli] = cGamma_.value() * Gamma_.value() * pOH[celli] * pow(T_[celli], -0.5);
    }

    volScalarField fvDestr =
            pow(36.0 * constant::mathematical::pi / pow(rhos_, 2.0), 1.0/3.0)
            * pow(cNp_ * Na_, 1.0/3.0)
            * pow(rhosFv_, 2.0/3.0)
            * sootOxRate;
*/
