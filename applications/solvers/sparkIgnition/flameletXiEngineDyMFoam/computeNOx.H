
globalThermNOxRR = 0;
globalThermNOxLib = 0;
globalThermNOxDestr = 0;

/*
tmp<fv::convectionScheme<scalar> > mvConvection
(
    fv::convectionScheme<scalar>::New
    (
        mesh,
        fields,
        phi,
        mesh.divScheme("div(phi,Yi_h)")
    )
);
*/

volScalarField RRNOPollutant
(
    IOobject
    (
        "RRNOPollutant",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimensionSet (1,-3,-1,0,0), 0.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField RRNOPollutantMix
(
    IOobject
    (
        "RRNOPollutantMix",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimensionSet (1,-3,-1,0,0), 0.0),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField RRNOPollutantLibDestr
(
    IOobject
    (
        "RRNOPollutantLibDestr",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zero", dimensionSet (1,-3,-1,0,0), 0.0),
    zeroGradientFvPatchScalarField::typeName
);


if(foundAllNOxSpecies)
{
    if(NOInitFromLSFTab)
    {
        //- Update YNOFlameFront
        bool udpatedYNOFlameFront = false;
        volScalarField YNOFromLSFTab(unstrainedLaminarFlameSpeed->getFromTable(YNONameFromLSFTab));

        if (YNOFromLSFTab.dimensions() == YNOFlameFront.dimensions())
        {
            YNOFlameFront = YNOFromLSFTab*(1.0 - b);
            udpatedYNOFlameFront = true;
        }
        else
        {
            WarningInFunction
                << "Trying to update '" << YNOFlameFront.name() 
                <<"' field with '" << YNOFromLSFTab.name() 
                << "' field, which has different dimensions!"<< nl
                << "Field '" << YNOFlameFront.name()  << "' not updated!" << endl;
        }
        
        //- Update YNOPollutant, imposing their concentration equal to YNOFlameFront
        //  across the flame brush
        if(udpatedYNOFlameFront)
        {
            forAll(rho, celli)
            {
                if 
                (
                    b[celli] > bMinForNOInit
                    &&
                    b[celli] < bMaxForNOInit
                )
                {
                    //-) 1st test -> direct initialization. 
                    //Limit: strongly dependendt on bMinForNOInit and bMaxForNOInit values.
                    //YNOPollutant[celli] = YNOFlameFront[celli];   
                                                                    
                    //-) 2nd test -> ensure min value of YNOPollutant not lower than YNOFlameFront
                    YNOPollutant[celli] = max(YNOFlameFront[celli], YNOPollutant[celli]);
                } 
            }
        }
    }


    scalar maxRRNO = -GREAT;
    scalar TatMaxRRNO = 0;
    scalar O2atMaxRRNO = 0;
    scalar N2atMaxRRNO = 0;
    scalar numFormAtMaxRRNO = 0;
    scalar denFormAtMaxRRNO = 0;
    scalar prodFormAtMaxRRNO = 0;
    scalar ZAtMaxRRNO = 0;
    scalar NOAtMaxRRNO = 0;

    volScalarField cNOPollutant=YNOPollutant * rho / NOPoll.W() / 1000.0;
    volScalarField cNOPollutantMix=NOxMix * rho / NOPoll.W() / 1000.0;
    volScalarField cNOPollutantLib=NOx * rho / NOPoll.W() / 1000.0;

    {

        volScalarField cO2 = Youtput[pollO2index] * rho / O2Poll.W() / 1000.0;

        volScalarField cN2 = Youtput[pollN2index]  * rho / N2Poll.W() / 1000.0;

        volScalarField cO = Youtput[pollOindex] * rho / OPoll.W() / 1000.0;

        volScalarField cOH = Youtput[pollOHindex] * rho / OHPoll.W() / 1000.0;

        volScalarField cH = Youtput[pollHindex]  * rho / HPoll.W() / 1000.0;

//        Info << "max cO2 = " << max(cO2) << ", min cO2 = " << min(cO2) << endl;
//        Info << "max cN2 = " << max(cN2) << ", min cN2 = " << min(cN2) << endl;
//        Info << "max cO = " << max(cO) << ", min cO = " << min(cO) << endl;
//        Info << "max cOH = " << max(cOH) << ", min cOH = " << min(cOH) << endl;
//        Info << "max cH = " << max(cH) << ", min cH = " << min(cH) << endl;

        if(max(cN2).value() > SMALL)
        {

            forAll(rho, celli)
            {

                // Heywood values

                scalar kif = 7.6e13 * ::exp(-38000/T[celli]);
                scalar kir = 1.6e13;
                scalar kiif = 6.4e9 * T[celli] * ::exp(-3150/T[celli]);
                scalar kiir = 1.5e9 * T[celli] * ::exp(-19500/T[celli]);
                scalar kiiif = 4.1e13;
                scalar kiiir = 2e14 * ::exp(-23650/T[celli]);

                scalar Kappa = (kif/kir)*(kiif/kiir);

                scalar numForm = 1.0 - ::pow(cNOPollutant[celli], 2.0)/(Kappa * max(SMALL,cO2[celli]) * cN2[celli]);
                scalar denForm = 1.0 + kir *  cNOPollutant[celli] / (kiif * max(SMALL,cO2[celli]) + kiiif * max(SMALL,cOH[celli]));

                scalar prod = 2.0 * NOPoll.W() * 1000.0 * kif * cO[celli] * cN2[celli];

                RRNOPollutant[celli] = prod * numForm/denForm;


                scalar numFormMix = 1.0 - ::pow(cNOPollutantMix[celli], 2.0)/(Kappa * max(SMALL,cO2[celli]) * cN2[celli]);
                scalar denFormMix = 1.0 + kir *  cNOPollutantMix[celli] / (kiif * max(SMALL,cO2[celli]) + kiiif * max(SMALL,cOH[celli]));

                scalar prodMix = 2.0 * NOPoll.W() * 1000.0 * kif * cO[celli] * cN2[celli];

                RRNOPollutantMix[celli] = prodMix * numFormMix/denFormMix;

                scalar numFormLib = 1.0 - ::pow(cNOPollutantLib[celli], 2.0)/(Kappa * max(SMALL,cO2[celli]) * cN2[celli]);
                scalar denFormLib = 1.0 + kir *  cNOPollutantLib[celli] / (kiif * max(SMALL,cO2[celli]) + kiiif * max(SMALL,cOH[celli]));

                scalar prodLib = 2.0 * NOPoll.W() * 1000.0 * kif * cO[celli] * cN2[celli];

                RRNOPollutantLibDestr[celli] = min(0.0, prodLib * numFormLib/(denFormLib+SMALL));
            }

        }
    }

    fvScalarMatrix YNOPollEqn
    (
        fvm::ddt(rho, YNOPollutant)
      + fvm::div(phi, YNOPollutant)
      - fvm::laplacian(thermo.mu() + rSct * turbulence->mut(), YNOPollutant)
      ==
        RRNOPollutant
    );
    
    YNOPollEqn.solve("Yi");

    YNOPollutant.max(0.0);
    YNOPollutant.correctBoundaryConditions();

}
else
{
    WarningIn("Cannot calculate NOx, since some requires species are not declared among the output species, add them in chemistryProperties") << endl;
}

globalThermNOxRR = fvc::domainIntegrate(rho*RRNOPollutant).value();
globalThermNOxDestr = fvc::domainIntegrate(rho*RRNOPollutantLibDestr).value();


