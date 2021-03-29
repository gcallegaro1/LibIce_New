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

    dimensionedScalar mwPrecursor("zero", dimMass/dimMoles, 0.0);

    forAll(Ni, i)
    {

        if(psiReactionThermo_.composition().Y()[i].name() == precursor_)
        {
            precursorIndex = i;
            mwPrecursor.value() = gasProperties_[i].W();
        }
        if(psiReactionThermo_.composition().Y()[i].name() == "O2")
        {
            O2Index = i;
        }
        if(psiReactionThermo_.composition().Y()[i].name() == "OH")
        {
            OHIndex = i;
        }
        
        if(i == precursorIndex)
        {
            if(!includePrecursorConsumption_)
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
                
            }
            else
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
                        (psiReactionThermo_.composition().Y()[i]+consumedPrecursor_) /
                        dimensionedScalar("mw" + Foam::name(i),dimensionSet(1, 0, 0, 0, -1, 0, 0), gasProperties_[i].W())
                    )
                );
                
                forAll(Ni[i], celli)
                {
                    Ni[i][celli] = max(SMALL, Ni[i][celli]);    
                }

            
            }                
        }
        else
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
        }
        
        Ntot += Ni[i];

    }

    
    Info << "1" << endl;
    volScalarField Xc = Ni[precursorIndex]/Ntot;
    forAll(Xc, celli)
    {
        Xc[celli] = max(Xc[celli], 0.0);
    }
    forAll(Xc.boundaryField(), patchi)
    {
        forAll(Xc.boundaryField()[patchi], facei)
        {
            Xc.boundaryField()[patchi][facei] = max(0.0, Xc.boundaryField()[patchi][facei]);
        }
    }
        
    Info << "Xc max = " << max(Xc).value() << ", Xc min = " << min(Xc).value() << endl;

    Info << "2" << endl;
    volScalarField nucleation = aAlpha_ * pow((Xc * psiReactionThermo_.p())/(RR_*T_), lAlpha_) * exp(-TaAlpha_/T_);

    Info << "3" << endl;
    volScalarField nucleationForRhosFv = aAlpha_ * Mp_ * pow((Xc * psiReactionThermo_.p())/(RR_*T_), lAlpha_) * exp(-TaAlpha_/T_);

    Info << "4" << endl;
    volScalarField sootMeanVolume = (rhosFv_ / rhos_ ) / (Na_ * cNp_ + dimensionedScalar("VSMALL", dimless/dimVol, VSMALL)) ;

    Info << "5" << endl;
    volScalarField sootMeanD = pow(6.0 * sootMeanVolume / constant::mathematical::pi, 1.0 / 3.0);

    Info << "6" << endl;
    volScalarField coagulation = Cbeta_ * pow(24.0 * RR_ * T_ * Na_ /rhos_, 0.5) * pow(sootMeanD, 0.5);

    Info << "7" << endl;
    volScalarField surfGrowth = bBeta_  * pow((Xc * psiReactionThermo_.p())/(RR_*T_), mBeta_) * exp(-TaBeta_/T_)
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

    Info << "8" << endl;

    volScalarField cOH = psiReactionThermo_.rho()*psiReactionThermo_.composition().Y(OHIndex)/mwOH_;
    volScalarField pOH = cOH*T_*RR_;

    volScalarField XOH = Ni[OHIndex]/Ntot;

    volScalarField sootOxRate = Coxi_*Comega_*etaColl_*XOH*psiReactionThermo_.p()/(RR_*sqrt(T_));

    volScalarField fvDestr = sootOxRate * pow((constant::mathematical::pi*cNp_*Na_),1.0/3.0)*pow(6.0 * rhosFv_ / rhos_, 2.0/3.0);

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

    volScalarField XO2 = Ni[O2Index]/Ntot;    
    
    forAll(sootO2OxRate, celli)
    {
        sootO2OxRate[celli] = c6Ox_.value()*XO2[celli]*psiReactionThermo_.p()[celli]/(RR_.value()*sqrt(T_[celli]))*exp(-TaOx_.value()/T_[celli]);
    }
    
    {
        fvDestr = sootOxRate * pow((constant::mathematical::pi*cNp_*Na_),1.0/3.0)*pow(6.0 * rhosFv_ / rhos_, 2.0/3.0);
        if(includeO2Oxidation_)
        {
            fvDestrO2 = sootO2OxRate * pow((constant::mathematical::pi*cNp_*Na_),1.0/3.0)*pow(6.0 * rhosFv_ / rhos_, 2.0/3.0);
        }            
    }
    
    if(includeO2Oxidation_)
    {
        fvDestr += fvDestrO2;    
    }
    
    
