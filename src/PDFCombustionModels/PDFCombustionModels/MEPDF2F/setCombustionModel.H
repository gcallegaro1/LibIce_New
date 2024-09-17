    

    PtrList<scalarField> Ytmp(thermoAvg.composition().Y().size());
    forAll(Ytmp, ns)
    {
        Ytmp.set
        (
            ns,
            new scalarField(thermoAvg.composition().Y()[ns].internalField())
        );
    }
    scalarField hTmp = hAvg.internalField();
    scalarField rhoTmp = rhoAvg.internalField();

    forAll(thermoAvg.composition().Y(), ns)
    {
        volScalarField::Internal& iY = thermoAvg.composition().Y()[ns];
        iY = MEPDFFields_[nf].Y()[ns];
    }

    volScalarField::Internal& ih = hAvg;
    ih = MEPDFFields_[nf].h().internalField();

    forAll(ih, celli)
    {
        scalar Hf = 0.0;
        //Pout << "h pre = " << ih[celli] << ", hTmp = " << hTmp[celli] << endl;
        forAll(Y(), ns)
        {
            ih[celli] -= MEPDFFields_[nf].Y()[ns][celli]*gasProperties_[ns].Hf();
            Hf += MEPDFFields_[nf].Y()[ns][celli]*gasProperties_[ns].Hf();
        }
        //Pout << "h post = " << ih[celli] << ", Hf = " << Hf << endl;
    }


    volScalarField::Internal& irho = rhoAvg;
    irho = MEPDFFields_[nf].rho().internalField();

    thermoAvg.correct();

    chemistry_.solve(hAvg.mesh().time().deltaTValue());

    forAll(thermoAvg.composition().Y(), ns)
    {

        volScalarField::Internal& RRi = MEPDFFields_[nf].RR()[ns];
        scalarField& iRRi = RRi;

        scalarField chemRR = chemistry_.RR(ns);

        forAll(iRRi, celli)
        {
            iRRi[celli] = chemRR[celli]; //combustion.R(thermoAvg.composition().Y()[ns])().source()[celli];
        }



    }

    volScalarField::Internal& Qi = MEPDFFields_[nf].Q();
    scalarField& iQi = Qi;
    //iQi = chemistry_.Qdot()().internalField()/MEPDFFields_[nf].rho().internalField()*rho().internalField();
    iQi = chemistry_.Qdot()().internalField();

    forAll(thermoAvg.composition().Y(), ns)
    {
        volScalarField::Internal& iY = thermoAvg.composition().Y()[ns];
        scalarField& iYi = iY;
        iYi = Ytmp[ns];
    }

    scalarField& ihi = ih;
    ihi = hTmp;

    scalarField& irhoi = irho;
    irhoi = rhoTmp;

    thermoAvg.correct();

/*
    {
        // check

        Info << "CHECK after, max h = " << max(hAvg).value() << ", min h = " << min(hAvg).value() << endl;

        forAll(Ytmp, ns)
        {
            Info << "CHECK after, " <<  thermoAvg.composition().Y()[ns].name() << ", max = " << max(thermoAvg.composition().Y()[ns]).value() << ", min = " << min(thermoAvg.composition().Y()[ns]).value() << endl;
        }

        Info << "CHECK after, max T = " << max(thermoAvg.T()).value() << ", min T = " << min(thermoAvg.T()).value() << endl;

        Info << "CHECK after, max rho = " << max(thermoAvg.rho()).value() << ", min T = " << min(thermoAvg.rho()).value() << endl;

    }
*/
