    // calculate gamma*n

    PtrList<volScalarField> Ni(psiReactionThermo_.composition().Y().size());

    label precursorIndex = -1;
    label O2Index = -1;
    label OHIndex = -1;

    volScalarField Ntot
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

        Ntot += Ni[i];

    }


    volScalarField Xc = Ni[precursorIndex]/Ntot;

/*
    Info << "max Xc pre consumpion = " << max(Xc).value() << endl;

    if(includePrecursorConsumption_)
    {
        volScalarField consumedNi
        (
            IOobject
            (
                "consumedNi",
                psiReactionThermo_.T().mesh().time().timeName(),
                psiReactionThermo_.T().mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            consumedPrecursor_/
            dimensionedScalar("mw",dimensionSet(1, 0, 0, 0, -1, 0, 0), gasProperties_[precursorIndex].W())
        );  
        
        Xc -= consumedNi/Ntot; 
        
        forAll(Xc, celli)
        {
            Xc[celli] = max(0.0, Xc[celli]);
        } 

        Info << "max Xc post consumpion = " << max(Xc).value() << endl;
    }
*/

    volScalarField alpha = Calpha_ * pow(rho_, 2.0) * pow(T_, 0.5) * Xc * exp(-Talpha_/T_);

    volScalarField beta = Cbeta_ * pow(T_, 0.5);

    volScalarField gamma = Cgamma_ * rho_ * pow(T_, 0.5) * Xc * exp(-Tgamma_/T_);

    volScalarField delta = Cdelta_ * alpha;

    volScalarField sootOxRate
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

if (sootOxModel_=="FJ")
{
    volScalarField cOH = psiReactionThermo_.rho()*psiReactionThermo_.composition().Y(OHIndex)/mwOH_;
    volScalarField pOH = cOH*T_*RR_;

    forAll(sootOxRate, celli)
    {
        sootOxRate[celli] = cGamma_.value() * Gamma_.value() * pOH[celli] * pow(T_[celli], -0.5);
    }
}
    
else if (sootOxModel_=="NSC")
{ 
    volScalarField cO2 = psiReactionThermo_.rho()*psiReactionThermo_.composition().Y(O2Index)/mwO2_;
    volScalarField pO2 = cO2*T_*RR_;

    volScalarField kA = kA_a_*exp(kA_Ta_/T_);
    volScalarField kB = kB_a_*exp(kB_Ta_/T_);
    volScalarField kT = kT_a_*exp(kT_Ta_/T_);
    volScalarField kZ = kZ_a_*exp(kZ_Ta_/T_);


    forAll(sootOxRate, celli)
    {
       sootOxRate[celli] = Coxi_.value()*(kA[celli]*pO2[celli]*pow(1.0+(kT[celli]/(kB[celli]*pO2[celli])), -1.0)/(1.0+kZ[celli]*pO2[celli]) + kB[celli]*pO2[celli]*(1.0-pow(1.0+(kT[celli]/(kB[celli]*pO2[celli])), -1.0)));
    }
}
    
else if (sootOxModel_=="LBT")  
{
    volScalarField cO2 = psiReactionThermo_.rho()*psiReactionThermo_.composition().Y(O2Index)/mwO2_;
    volScalarField pO2 = cO2*T_*RR_;

    volScalarField kLBT = kLBT_a_*exp(kLBT_Ta_/T_);

    forAll(sootOxRate, celli)
    {
        sootOxRate[celli] = kLBT[celli]*pO2[celli]* pow(T_[celli], -0.5);
    }
}
    
else 
{
  FatalError
    <<"flameletMoss::New(const dictionary&) : " << endl
    <<"unknown sootOxModelType type"  << endl
    << sootOxModel_ << endl
    << "Valid sootOxModel types are : NSC, FJ and LBT" << abort(FatalError);
}
 
    volScalarField fvDestr =
            pow(36.0 * constant::mathematical::pi / pow(rhos_, 2.0), 1.0/3.0)
            * pow(cNp_ * Na_, 1.0/3.0)
            * pow(rhosFv_, 2.0/3.0)
            * sootOxRate;

