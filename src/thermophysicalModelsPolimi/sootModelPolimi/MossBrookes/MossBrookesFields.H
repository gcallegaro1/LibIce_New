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

    const volScalarField* oxidizerPtr; 
    const volScalarField* precursorPtr; 
    const volScalarField* XcPtr;

    forAll(Ni, i)
    {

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

    Info << "1" << endl;

    if(!useOutputSpecies_)
    {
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
        }
    }

    Info << "2" << endl;
    
    if(!useOutputSpecies_)
    {    
        XcPtr = new volScalarField(Ni[precursorIndex]/Ntot);               
    }
    else
    {
        const volScalarField& YoutputPrecursor =      
        const_cast<const volScalarField&>
        (
            rho_.mesh().lookupObject<volScalarField>("output-"+precursor_)
        );
        
        volScalarField nPrecursor = YoutputPrecursor/wPrecursor_;
        
        XcPtr = new volScalarField(nPrecursor/Ntot);               
    }

    Info << "3" << endl;
    
    const volScalarField& Xc = *XcPtr;
    
    volScalarField nucleation = aAlpha_ * pow((Xc * psiReactionThermo_.p())/(RR_*T_), lAlpha_) * exp(-TaAlpha_/T_);

    volScalarField nucleationForRhosFv = aAlpha_ * Mp_ * pow((Xc * psiReactionThermo_.p())/(RR_*T_), lAlpha_) * exp(-TaAlpha_/T_);

//    volScalarField sootMeanVolume = (rhosFv_ / rhos_ ) / (Na_ * cNp_ + dimensionedScalar("VSMALL", dimless/dimVol, VSMALL)) ;
    volScalarField sootMeanVolume = (rhosFv_ / rhos_ ) / (Na_ * cNp_ + dimensionedScalar("SMALL", dimless/dimVol, SMALL)) ;

    volScalarField sootMeanD = pow(6.0 * sootMeanVolume / constant::mathematical::pi, 1.0 / 3.0);

    volScalarField coagulation = Cbeta_ * pow(24.0 * RR_ * T_ * Na_ /rhos_, 0.5) * pow(sootMeanD, 0.5);

    volScalarField surfGrowth
    (
        IOobject
        (
            "surfGrowth",
            psiReactionThermo_.T().time().timeName(),
            psiReactionThermo_.T().db(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        psiReactionThermo_.T().mesh(),
        dimensionedScalar("zero", dimensionSet(1, -3, -1, 0, 0, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    if(max(cNp_).value() > SMALL)
    {
        surfGrowth = bBeta_  * pow((Xc * psiReactionThermo_.p())/(RR_*T_), mBeta_) * exp(-TaBeta_/T_)
                                *
                                pow
                                (
                                    pow
                                    (
                                        (constant::mathematical::pi*cNp_*Na_)
                                        ,
                                        1.0/3.0
                                    )
                                    *
                                    pow
                                    (
                                        6.0 * rhosFv_ / rhos_, 2.0/3.0
                                    )
                                    ,
                                    nBeta_
                                );
    }
    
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

    volScalarField sootO2OxRate
    (
        IOobject
        (
            "sootO2OxRate",
            psiReactionThermo_.T().time().timeName(),
            psiReactionThermo_.T().db(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        psiReactionThermo_.T().mesh(),
        dimensionedScalar("RRsootOx", dimensionSet(1, -2, -1, 0, 0, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );


    Info << "4" << endl;

    if (sootOxModel_ == "FJ")
    {
        if(!useOutputSpecies_)
        {

            volScalarField cOH = psiReactionThermo_.rho()*psiReactionThermo_.composition().Y(OHIndex)/mwOH_;
            volScalarField pOH = cOH*T_*RR_;

            volScalarField XOH = Ni[OHIndex]/Ntot;

            volScalarField cO2 = psiReactionThermo_.rho()*psiReactionThermo_.composition().Y(O2Index)/mwO2_;
            volScalarField pO2 = cO2*T_*RR_;

            volScalarField XO2 = Ni[O2Index]/Ntot;

            forAll(sootOxRate, celli)
            {
                sootOxRate[celli] = Coxi_.value()*Comega_.value()*etaColl_.value()*XOH[celli]*psiReactionThermo_.p()[celli]/(RR_.value()*sqrt(T_[celli]));
                sootO2OxRate[celli] = c6Ox_.value()*XO2[celli]*psiReactionThermo_.p()[celli]/(RR_.value()*sqrt(T_[celli]))*exp(-TaOx_.value()/T_[celli]);
            }
        }
        else
        {

            const volScalarField& YoutputOH =      
            const_cast<const volScalarField&>
            (
                rho_.mesh().lookupObject<volScalarField>("output-OH")
            );

            volScalarField cOH = psiReactionThermo_.rho()*YoutputOH/mwOH_;
            volScalarField pOH = cOH*T_*RR_;
            volScalarField XOH = pOH/psiReactionThermo_.p();

            const volScalarField& YoutputO2 =      
            const_cast<const volScalarField&>
            (
                rho_.mesh().lookupObject<volScalarField>("output-O2")
            );

            volScalarField cO2 = psiReactionThermo_.rho()*YoutputO2/mwO2_;
            volScalarField pO2 = cO2*T_*RR_;
            volScalarField XO2 = pO2/psiReactionThermo_.p();
            
            const volScalarField& p = psiReactionThermo_.p();

            forAll(sootOxRate, celli)
            {
                sootOxRate[celli] = Coxi_.value()*Comega_.value()*etaColl_.value()*XOH[celli]*p[celli]/(RR_.value()*sqrt(T_[celli]));
                sootO2OxRate[celli] = c6Ox_.value()*XO2[celli]*p[celli]/(RR_.value()*sqrt(T_[celli]))*exp(-TaOx_.value()/T_[celli]);
            }
        }
    }

    else if (sootOxModel_ == "NSC")
    {

        if(!useOutputSpecies_)
        {
            volScalarField cO2 = psiReactionThermo_.rho()*psiReactionThermo_.composition().Y(O2Index)/mwO2_;
            volScalarField pO2 = cO2*T_*RR_;

            volScalarField kA = kA_a_*exp(kA_Ta_/T_);
            volScalarField kB = kB_a_*exp(kB_Ta_/T_);
            volScalarField kT = kT_a_*exp(kT_Ta_/T_);
            volScalarField kZ = kZ_a_*exp(kZ_Ta_/T_);

            forAll(sootOxRate, celli)
            {
               sootOxRate[celli] = Coxi_.value()
               *
               (kA[celli]*pO2[celli]*pow(1.0+(kT[celli]/(kB[celli]*pO2[celli])), -1.0)/(1.0+kZ[celli]*pO2[celli]) + kB[celli]*pO2[celli]*(1.0-pow(1.0+(kT[celli]/(kB[celli]*pO2[celli])), -1.0)));
            }
        }
        else
        {

            const volScalarField& YoutputO2 =      
            const_cast<const volScalarField&>
            (
                rho_.mesh().lookupObject<volScalarField>("output-O2")
            );

            volScalarField cO2 = psiReactionThermo_.rho()*YoutputO2/mwO2_;
            volScalarField pO2 = cO2*T_*RR_;

            volScalarField kA = kA_a_*exp(kA_Ta_/T_);
            volScalarField kB = kB_a_*exp(kB_Ta_/T_);
            volScalarField kT = kT_a_*exp(kT_Ta_/T_);
            volScalarField kZ = kZ_a_*exp(kZ_Ta_/T_);

            forAll(sootOxRate, celli)
            {
               sootOxRate[celli] = Coxi_.value()
               *
               (kA[celli]*pO2[celli]*pow(1.0+(kT[celli]/(kB[celli]*pO2[celli])), -1.0)/(1.0+kZ[celli]*pO2[celli]) + kB[celli]*pO2[celli]*(1.0-pow(1.0+(kT[celli]/(kB[celli]*pO2[celli])), -1.0)));
            }
        }
    }

    else if (sootOxModel_ == "LBT")
    {
        if(!useOutputSpecies_)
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

            const volScalarField& YoutputO2 =      
            const_cast<const volScalarField&>
            (
                rho_.mesh().lookupObject<volScalarField>("output-O2")
            );

            volScalarField cO2 = psiReactionThermo_.rho()*YoutputO2/mwO2_;

            volScalarField pO2 = cO2*T_*RR_;

            volScalarField kLBT = kLBT_a_*exp(kLBT_Ta_/T_);

            forAll(sootOxRate, celli)
            {
                sootOxRate[celli] = kLBT[celli]*pO2[celli]* pow(T_[celli], -0.5);
            }
        }
       
    }
    else
    {
          FatalError
            <<"flameletMossBrookes::New(const dictionary&) : " << endl
            <<"unknown sootOxModelType type"  << endl
            << sootOxModel_ << endl
            << "Valid sootOxModel types are : NSC, FJ and LBT" << abort(FatalError);
    }

    Info << "5" << endl;

    volScalarField fvDestr
    (
        IOobject
        (
            "fvDestr",
            psiReactionThermo_.T().time().timeName(),
            psiReactionThermo_.T().db(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        psiReactionThermo_.T().mesh(),
        dimensionedScalar("zero", dimensionSet(1, -3, -1, 0, 0, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );

    volScalarField fvDestrO2
    (
        IOobject
        (
            "fvDestr",
            psiReactionThermo_.T().time().timeName(),
            psiReactionThermo_.T().db(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        psiReactionThermo_.T().mesh(),
        dimensionedScalar("zero", dimensionSet(1, -3, -1, 0, 0, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );
    
    if(max(rhosFv_).value() > SMALL)
    {
        fvDestr = sootOxRate * pow((constant::mathematical::pi*cNp_*Na_),1.0/3.0)*pow(6.0 * rhosFv_ / rhos_, 2.0/3.0);
        if(includeO2Oxidation_)
        {
            fvDestrO2 = sootO2OxRate * pow((constant::mathematical::pi*cNp_*Na_),1.0/3.0)*pow(6.0 * rhosFv_ / rhos_, 2.0/3.0);
        }            
    }
    
    Info << "end 5" << endl;


