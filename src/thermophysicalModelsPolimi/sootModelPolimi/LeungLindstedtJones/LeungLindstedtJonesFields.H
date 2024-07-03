    // calculate gamma*n

    PtrList<volScalarField> Ni(psiReactionThermo_.composition().Y().size());

    label precursorIndex = -1;
    label O2Index = -1;
    label OHIndex = -1;
    label OIndex= -1; //O oxydation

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

    //const volScalarField* oxidizerPtr;
    //const volScalarField* precursorPtr;
    //volScalarField* XcPtr;

    volScalarField Xc
    (
        IOobject
        (
            "Xc",
            psiReactionThermo_.T().time().timeName(),
            psiReactionThermo_.T().db(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        psiReactionThermo_.T().mesh(),
        dimensionedScalar("molFrac", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );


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

        if(psiReactionThermo_.composition().Y()[i].name() == precursor_)
        {
            Ni[i] -= consPrec_/dimensionedScalar("mw" + Foam::name(i),dimensionSet(1, 0, 0, 0, -1, 0, 0), gasProperties_[i].W());
        }

        Ntot += Ni[i];
    }

    //Info << "1" << endl;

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
            if(psiReactionThermo_.composition().Y()[i].name() == "O") //O oxydation
            {
                OIndex = i;
            }
        }
    }

    //Info << "2" << endl;

    if(!useOutputSpecies_)
    {
        Xc = Ni[precursorIndex]/Ntot;
    }
    else
    {
        if(rho_.mesh().foundObject<volScalarField>("output-"+precursor_))
        {
            const volScalarField& YoutputPrecursor =
            const_cast<const volScalarField&>
            (
                rho_.mesh().lookupObject<volScalarField>("output-"+precursor_)
            );

            volScalarField nPrecursor = (YoutputPrecursor-consPrec_)/wPrecursor_;

            Xc = nPrecursor/Ntot;
        }
        else
        {
            const volScalarField& YoutputPrecursor =
            const_cast<const volScalarField&>
            (
                rho_.mesh().lookupObject<volScalarField>("Youtput"+precursor_)
            );

            volScalarField nPrecursor = (YoutputPrecursor-consPrec_)/wPrecursor_;

            Xc = nPrecursor/Ntot;
        }
    }

    //Pout << "3" << endl;

   // volScalarField& Xc = *XcPtr;

    forAll(Xc, celli)
    {
        Xc[celli] = max(Xc[celli], 0.0);
    }

    volScalarField::Boundary& bXc = Xc.boundaryFieldRef();

    forAll(Xc.boundaryField(), patchi)
    {
        forAll(Xc.boundaryField()[patchi], facei)
        {
            bXc[patchi][facei] = max(Xc.boundaryField()[patchi][facei], 0.0);
        }
    }

    Info << "max Xc = " << max(Xc).value() << ", min Xc = " << min(Xc).value() << endl;

    volScalarField nucleation =  2.0/Cmin_ * aAlpha_ * pow((Xc * psiReactionThermo_.p())/(RR_*T_), lAlpha_) * exp(-TaAlpha_/T_);

    volScalarField nucleationForRhosFv = aAlpha_ * Cmin_ * mwC_ * pow((Xc * psiReactionThermo_.p())/(RR_*T_), lAlpha_) * exp(-TaAlpha_/T_);

    volScalarField sootMeanVolumeNa = (rhosFv_ / rhos_ ) / (cNp_ + dimensionedScalar("SMALL", dimMoles/dimVol, SMALL) );

    sootMeanVolumeNa.max(0.0);

    volScalarField sootMeanD = pow(6.0 * sootMeanVolumeNa / Na_ / constant::mathematical::pi, 1.0 / 3.0);

    volScalarField coagulation =  Cbeta_ * pow(24.0 * RR_ * T_ * Na_ /rhos_, 0.5) * pow(sootMeanD, 0.5);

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
        forAll(surfGrowth, celli)
        {
            surfGrowth[celli] =
                            mwC_.value() * bBeta_.value()  * pow((Xc[celli] * psiReactionThermo_.p()[celli])/(RR_.value()*T_[celli]), mBeta_.value()) * exp(-TaBeta_.value()/T_[celli])
                            *
                            pow
                            (
                                pow
                                (
                                    (constant::mathematical::pi*max(cNp_[celli],0.0)*Na_.value())
                                    ,
                                    1.0/3.0
                                )
                                *
                                pow
                                (
                                    6.0 * max(rhosFv_[celli],0.0) / rhos_.value(), 1.0/3.0
                                )
                                ,
                                nBeta_.value()
                            );
        }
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

    volScalarField sootOOxRate
    (
        IOobject
        (
            "sootOOxRate",
            psiReactionThermo_.T().time().timeName(),
            psiReactionThermo_.T().db(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        psiReactionThermo_.T().mesh(),
        dimensionedScalar("RRsootOx", dimensionSet(1, -2, -1, 0, 0, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );  //O oxydation


    //Pout << "4" << endl;

    if (sootOxModel_ == "FJ")
    {
        if(!useOutputSpecies_)
        {

            volScalarField cOH = psiReactionThermo_.rho()*(psiReactionThermo_.composition().Y(OHIndex)-consOH_)/mwOH_;
            volScalarField pOH = cOH*T_*RR_;

            volScalarField XOH = Ni[OHIndex]/Ntot;

            volScalarField cO2 = psiReactionThermo_.rho()*(psiReactionThermo_.composition().Y(O2Index)-consO2_)/mwO2_;
            volScalarField pO2 = cO2*T_*RR_;

            volScalarField XO2 = Ni[O2Index]/Ntot;

            volScalarField cO = psiReactionThermo_.rho()*(psiReactionThermo_.composition().Y(OIndex)-consO_)/mwO_; //O oxydation
            volScalarField pO = cO*T_*RR_;

            volScalarField XO = Ni[OIndex]/Ntot;

            forAll(sootOxRate, celli)
            {
//                sootOxRate[celli] = ComegaOH_.value()*etaColl_.value()*XOH[celli]*p[celli]/(RR_.value()*sqrt(T_[celli]));

                sootOxRate[celli]   = mwC_.value() * cOmegaOH_.value()*max(XOH[celli], 0.0)*psiReactionThermo_.p()[celli]/(RR_.value()*sqrt(T_[celli]))*etaColl_.value();

                sootOOxRate[celli]   = mwC_.value() * cOmegaO_.value()*max(XO[celli], 0.0)*psiReactionThermo_.p()[celli]/(RR_.value()*sqrt(T_[celli]))*etaCollO_.value(); //O oxydation

                sootO2OxRate[celli] = mwC_.value() * cOmegaO2_.value()*max(XO2[celli], 0.0)*psiReactionThermo_.p()[celli]/(RR_.value()*sqrt(T_[celli]))*exp(-TaOx_.value()/T_[celli]);
            }
        }
        else
        {

            if(rho_.mesh().foundObject<volScalarField>("output-OH"))
            {
                //Pout << "output-OH" << endl;
                const volScalarField& YoutputOH =
                const_cast<const volScalarField&>
                (
                    rho_.mesh().lookupObject<volScalarField>("output-OH")
                );

                volScalarField cOH = psiReactionThermo_.rho()*(YoutputOH-consOH_)/mwOH_;
                volScalarField pOH = cOH*T_*RR_;
                volScalarField XOH = pOH/psiReactionThermo_.p();

                const volScalarField& YoutputO =
                const_cast<const volScalarField&>
                (
                    rho_.mesh().lookupObject<volScalarField>("output-O")
                );

                volScalarField cO = psiReactionThermo_.rho()*(YoutputO-consO_)/mwO_;
                volScalarField pO = cO*T_*RR_;
                volScalarField XO = pO/psiReactionThermo_.p();


                const volScalarField& YoutputO2 =
                const_cast<const volScalarField&>
                (
                    rho_.mesh().lookupObject<volScalarField>("output-O2")
                );

                volScalarField cO2 = psiReactionThermo_.rho()*(YoutputO2-consO2_)/mwO2_;
                volScalarField pO2 = cO2*T_*RR_;
                volScalarField XO2 = pO2/psiReactionThermo_.p();

                const volScalarField& p = psiReactionThermo_.p();

                forAll(sootOxRate, celli)
                {
                    sootOxRate[celli]   = mwC_.value() * cOmegaOH_.value()*max(XOH[celli], 0.0)*p[celli]/(RR_.value()*sqrt(T_[celli]))*etaColl_.value();

                    sootOOxRate[celli]   = mwC_.value() * cOmegaO_.value()*max(XO[celli], 0.0)*p[celli]/(RR_.value()*sqrt(T_[celli]))*etaCollO_.value(); //O oxydation

                    sootO2OxRate[celli] = mwC_.value() * cOmegaO2_.value()*max(XO2[celli], 0.0)*p[celli]/(RR_.value()*sqrt(T_[celli]))*exp(-TaOx_.value()/T_[celli]);
                }
                //Pout << "output-OH end" << endl;
            }
            else
            {

                //Pout << "YoutputOH" << endl;

                const volScalarField& YoutputOH =
                const_cast<const volScalarField&>
                (
                    rho_.mesh().lookupObject<volScalarField>("YoutputOH")
                );

                volScalarField cOH = psiReactionThermo_.rho()*(YoutputOH-consOH_)/mwOH_;
                volScalarField pOH = cOH*T_*RR_;
                volScalarField XOH = pOH/psiReactionThermo_.p();

                const volScalarField& YoutputO =
                const_cast<const volScalarField&>
                (
                    rho_.mesh().lookupObject<volScalarField>("YoutputO")
                );

                volScalarField cO = psiReactionThermo_.rho()*(YoutputO-consO_)/mwO_;
                volScalarField pO = cO*T_*RR_;
                volScalarField XO = pO/psiReactionThermo_.p();


                const volScalarField& YoutputO2 =
                const_cast<const volScalarField&>
                (
                    rho_.mesh().lookupObject<volScalarField>("YoutputO2")
                );

                volScalarField cO2 = psiReactionThermo_.rho()*(YoutputO2-consO2_)/mwO2_;
                volScalarField pO2 = cO2*T_*RR_;
                volScalarField XO2 = pO2/psiReactionThermo_.p();

                const volScalarField& p = psiReactionThermo_.p();

                forAll(sootOxRate, celli)
                {
                    sootOxRate[celli]   = mwC_.value() * cOmegaOH_.value()*max(XOH[celli], 0.0)*p[celli]/(RR_.value()*sqrt(T_[celli]))*etaColl_.value();

                    sootOOxRate[celli]   = mwC_.value() * cOmegaO_.value()*max(XO[celli], 0.0)*p[celli]/(RR_.value()*sqrt(T_[celli]))*etaCollO_.value();

                    sootO2OxRate[celli] = mwC_.value() * cOmegaO2_.value()*max(XO2[celli], 0.0)*p[celli]/(RR_.value()*sqrt(T_[celli]))*exp(-TaOx_.value()/T_[celli]);
                }

                //Pout << "YoutputOH end" << endl;

            }
        }
    }

    else if (sootOxModel_ == "NSC")
    {

        if(!useOutputSpecies_)
        {
            volScalarField cO2 = psiReactionThermo_.rho()*psiReactionThermo_.composition().Y(O2Index)/mwO2_;
            volScalarField pO2 = cO2*T_*RR_;
            
            pO2 /= 101325; // pressure in atm 
            
            volScalarField kA = kA_a_*exp(kA_Ta_/T_);
            volScalarField kB = kB_a_*exp(kB_Ta_/T_);
            volScalarField kT = kT_a_*exp(kT_Ta_/T_);
            volScalarField kZ = kZ_a_*exp(kZ_Ta_/T_);
            
            volScalarField x = pow(1.0+(kT/(kB*pO2)), -1.0);
            
            forAll(sootOxRate, celli)
            {
               sootOxRate[celli] = 
                                    (kA[celli]*pO2[celli]/(1.0+kZ[celli]*pO2[celli])) * x[celli]
                                    + 
                                    kB[celli]*pO2[celli]*(1.0-x[celli]);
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

            pO2 /= 101325; // pressure in atm 

            volScalarField kA = kA_a_*exp(kA_Ta_/T_);
            volScalarField kB = kB_a_*exp(kB_Ta_/T_);
            volScalarField kT = kT_a_*exp(kT_Ta_/T_);
            volScalarField kZ = kZ_a_*exp(kZ_Ta_/T_);

            volScalarField x = pow(1.0+(kT/(kB*pO2)), -1.0);
            
            forAll(sootOxRate, celli)
            {
               sootOxRate[celli] = 
                                    (kA[celli]*pO2[celli]/(1.0+kZ[celli]*pO2[celli])) * x[celli]
                                    + 
                                    kB[celli]*pO2[celli]*(1.0-x[celli]);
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
            <<"flameletLeungLindstedtJones::New(const dictionary&) : " << endl
            <<"unknown sootOxModelType type"  << endl
            << sootOxModel_ << endl
            << "Valid sootOxModel types are : NSC, FJ and LBT" << abort(FatalError);
    }

    //Pout << "5" << endl;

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

    //O oxydation
    volScalarField fvDestrO
    (
        IOobject
        (
            "fvDestrO",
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
            "fvDestrO2",
            psiReactionThermo_.T().time().timeName(),
            psiReactionThermo_.T().db(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        psiReactionThermo_.T().mesh(),
        dimensionedScalar("zero", dimensionSet(1, -3, -1, 0, 0, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    );


    if
    (
        max(rhosFv_).value() > SMALL
        &&
        max(cNp_).value() > SMALL
    )
    {

        forAll(rho_,celli)
        {
            scalar cNpCorr = max(cNp_[celli], 0);
            scalar rhosFvCorr = max(rhosFv_[celli], 0);
            fvDestr[celli] = Coxi_.value() * sootOxRate[celli] * pow((constant::mathematical::pi*cNpCorr*Na_.value()),1.0/3.0)*pow(6.0 * rhosFvCorr / rhos_.value(), 2.0/3.0);

            if(includeOOxidation_)
            {
                fvDestrO[celli] = Coxi_.value() * sootOOxRate[celli] * pow((constant::mathematical::pi*cNpCorr*Na_.value()),1.0/3.0)*pow(6.0 * rhosFvCorr / rhos_.value(), 2.0/3.0);
            }

            if(includeO2Oxidation_)
            {
                fvDestrO2[celli] = Coxi_.value() * sootO2OxRate[celli] * pow((constant::mathematical::pi*cNpCorr*Na_.value()),1.0/3.0)*pow(6.0 * rhosFvCorr / rhos_.value(), 2.0/3.0);
            }
        }

    }

    //Pout << "end 5" << endl;


