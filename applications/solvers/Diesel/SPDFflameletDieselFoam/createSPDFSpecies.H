

PtrList<PtrList<volScalarField> > SPDFY(nStochasticFields);
PtrList<PtrList<volScalarField> > SPDFYtracers(nStochasticFields);

PtrList<PtrList<volScalarField> > SPDFYoutput(nStochasticFields);

PtrList<volScalarField> SPDFc(nStochasticFields);
PtrList<volScalarField> SPDFc0(nStochasticFields);
PtrList<volScalarField> SPDFcMax(nStochasticFields);
PtrList<volScalarField> SPDFnormalizedC(nStochasticFields);

PtrList<volScalarField> SPDFZ(nStochasticFields);


label nSpecies = Y.size();


forAll(SPDFY, kk)
{

    SPDFY.set
    (
        kk,
        new PtrList<volScalarField>(nSpecies)
    );

    forAll(SPDFY[kk], ns)
    {

        IOobject spdfYheader
        (
            "spdf" + Y[ns].name() +"sf" + Foam::name(kk),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ
        );


        // check if field exists and can be read
        if (spdfYheader.typeHeaderOk<volScalarField>(true))
        {

            SPDFY[kk].set
            (
                ns,
                new volScalarField
                (
                    IOobject
                    (
                        "spdf" + Y[ns].name() +"sf" + Foam::name(kk),
                        mesh.time().timeName(),
                        mesh,
                        IOobject::MUST_READ,
                        IOobject::AUTO_WRITE
                    ),
                    mesh
                )
            );

            if(!writeStochasticFields)
            {
                SPDFY[kk][ns].writeOpt() = IOobject::NO_WRITE;
            }

        }
        else
        {
            SPDFY[kk].set
            (
                ns,
                new volScalarField
                (
                    IOobject
                    (
                        "spdf" + Y[ns].name() +"sf" + Foam::name(kk),
                        mesh.time().timeName(),
                        mesh,
                        IOobject::NO_READ,
                        IOobject::AUTO_WRITE
                    ),
                    Y[ns]
                )
            );

            if(!writeStochasticFields)
            {
                SPDFY[kk][ns].writeOpt() = IOobject::NO_WRITE;
            }

        }

    }

}

forAll(SPDFYoutput, kk)
{
    SPDFYoutput.set
    (
        kk,
        #ifdef _dualFuelDualTable
        new PtrList<volScalarField>(flamelets.outputSpecies().size())
        #else
        new PtrList<volScalarField>(flamelets().outputSpecies().size())
        #endif
    );

    forAll(SPDFYoutput[kk], ns)
    {

        SPDFYoutput[kk].set
        (
            ns,
            new volScalarField
            (
                IOobject
                (
                    #ifdef _dualFuelDualTable
                    "spdf" + flamelets.outputSpecies()[ns] +"outputsf" + Foam::name(kk),
                    #else
                    "spdf" + flamelets().outputSpecies()[ns] +"outputsf" + Foam::name(kk),
                    #endif
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar("zero", dimless, 0.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );

        if(!writeStochasticFields)
        {
            SPDFYoutput[kk][ns].writeOpt() = IOobject::NO_WRITE;
        }

    }

}


forAll(SPDFYtracers, kk)
{

    SPDFYtracers.set
    (
        kk,
        new PtrList<volScalarField>(nSpecies)
    );

    forAll(SPDFYtracers[kk], ns)
    {

        IOobject SPDFYtracersheader
        (
            "spdf" + Y[ns].name() +"tracersf" + Foam::name(kk),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ
        );

        if (SPDFYtracersheader.typeHeaderOk<volScalarField>(true))
        {

            SPDFYtracers[kk].set
            (
                ns,
                new volScalarField
                (
                    IOobject
                    (
                        "spdf" + Y[ns].name() +"tracersf" + Foam::name(kk),
                        mesh.time().timeName(),
                        mesh,
                        IOobject::MUST_READ,
                        IOobject::AUTO_WRITE
                    ),
                    mesh
                )
            );

            if(!writeStochasticFields)
            {
                SPDFYtracers[kk][ns].writeOpt() = IOobject::NO_WRITE;
            }

        }
        else
        {
            SPDFYtracers[kk].set
            (
                ns,
                new volScalarField
                (
                    IOobject
                    (
                        "spdf" + Y[ns].name() +"tracersf" + Foam::name(kk),
                        mesh.time().timeName(),
                        mesh,
                        IOobject::NO_READ,
                        IOobject::AUTO_WRITE
                    ),
                    Ytracers[ns]
                )
            );

            if(!writeStochasticFields)
            {
                SPDFYtracers[kk][ns].writeOpt() = IOobject::NO_WRITE;
            }

        }

    }

}



forAll(SPDFZ, kk)
{

    IOobject spdfZheader
    (
        "SPDFZsf" + Foam::name(kk),
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ
    );

    // check if field exists and can be read
    if (spdfZheader.typeHeaderOk<volScalarField>(true))
    {

        SPDFZ.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "SPDFZsf" + Foam::name(kk),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh
            )
        );

        if(!writeStochasticFields)
        {
            SPDFZ[kk].writeOpt() = IOobject::NO_WRITE;
        }

    }
    else
    {
        SPDFZ.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "SPDFZsf" + Foam::name(kk),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                Z
            )
        );

        if(!writeStochasticFields)
        {
            SPDFZ[kk].writeOpt() = IOobject::NO_WRITE;
        }

    }

    fields.add(SPDFZ[kk]);

}



#ifdef _dualFuelDualTable
PtrList<volScalarField> SPDFZFuel1(nStochasticFields);
PtrList<volScalarField> SPDFZFuel2(nStochasticFields);

forAll(SPDFZFuel1, kk)
{

    IOobject spdfZheader
    (
        "SPDFZFuel1sf" + Foam::name(kk),
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ
    );

    // check if field exists and can be read
    if (spdfZheader.typeHeaderOk<volScalarField>(true))
    {

        SPDFZFuel1.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "SPDFZFuel1sf" + Foam::name(kk),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh
            )
        );

        if(!writeStochasticFields)
        {
            SPDFZFuel1[kk].writeOpt() = IOobject::NO_WRITE;
        }

    }
    else
    {
        SPDFZFuel1.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "SPDFZFuel1sf" + Foam::name(kk),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                ZFuel1
            )
        );

        if(!writeStochasticFields)
        {
            SPDFZFuel1[kk].writeOpt() = IOobject::NO_WRITE;
        }

    }

    fields.add(SPDFZFuel1[kk]);

}


forAll(SPDFZFuel2, kk)
{

    IOobject spdfZheader
    (
        "SPDFZFuel2sf" + Foam::name(kk),
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ
    );

    // check if field exists and can be read
    if (spdfZheader.typeHeaderOk<volScalarField>(true))
    {

        SPDFZFuel2.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "SPDFZFuel2sf" + Foam::name(kk),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh
            )
        );

        if(!writeStochasticFields)
        {
            SPDFZFuel2[kk].writeOpt() = IOobject::NO_WRITE;
        }

    }
    else
    {
        SPDFZFuel2.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "SPDFZFuel2sf" + Foam::name(kk),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                ZFuel2
            )
        );

        if(!writeStochasticFields)
        {
            SPDFZFuel2[kk].writeOpt() = IOobject::NO_WRITE;
        }

    }

    fields.add(SPDFZFuel2[kk]);

}

#endif

forAll(SPDFc, kk)
{

    IOobject spdfcheader
    (
        "SPDFcsf" + Foam::name(kk),
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ
    );

    // check if field exists and can be read
    if (spdfcheader.typeHeaderOk<volScalarField>(true))
    {

        SPDFc.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "SPDFcsf" + Foam::name(kk),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh
            )
        );

        if(!writeStochasticFields)
        {
            SPDFc[kk].writeOpt() = IOobject::NO_WRITE;
        }

    }
    else
    {
        SPDFc.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "SPDFcsf" + Foam::name(kk),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                c
            )
        );

        if(!writeStochasticFields)
        {
            SPDFc[kk].writeOpt() = IOobject::NO_WRITE;
        }

    }

    fields.add(SPDFc[kk]);

}

forAll(SPDFc0, kk)
{

    IOobject spdfc0header
    (
        "SPDFc0sf" + Foam::name(kk),
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ
    );

    // check if field exists and can be read
    if (spdfc0header.typeHeaderOk<volScalarField>(true))
    {

        SPDFc0.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "SPDFc0sf" + Foam::name(kk),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh
            )
        );

        if(!writeStochasticFields)
        {
            SPDFc0[kk].writeOpt() = IOobject::NO_WRITE;
        }

    }
    else
    {
        SPDFc0.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "SPDFc0sf" + Foam::name(kk),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar("zero", dimless, 0.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );

        if(!writeStochasticFields)
        {
            SPDFc0[kk].writeOpt() = IOobject::NO_WRITE;
        }

    }

    #ifdef _dualFuelDualTable
    SPDFc0[kk] = flamelets.c0
    (
        runTime.deltaTValue(),SPDFZFuel1[kk],SPDFZFuel2[kk],SPDFZ[kk],SPDFZ2,SPDFc[kk],SPDFc2,ChiSt,Tu,p,ShSource
    );
    #else
    SPDFc0[kk] = flamelets->c0
    (
        runTime.deltaTValue(),SPDFZ[kk],SPDFZ2,SPDFc[kk],SPDFc2,ChiSt,Tu,p,ShSource
    );
    #endif
}


forAll(SPDFcMax, kk)
{

    IOobject spdfcMaxheader
    (
        "SPDFcMaxsf" + Foam::name(kk),
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ
    );

    // check if field exists and can be read
    if (spdfcMaxheader.typeHeaderOk<volScalarField>(true))
    {

        SPDFcMax.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "SPDFcMaxsf" + Foam::name(kk),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh
            )
        );

        if(!writeStochasticFields)
        {
            SPDFcMax[kk].writeOpt() = IOobject::NO_WRITE;
        }

    }
    else
    {
        SPDFcMax.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "SPDFcMaxsf" + Foam::name(kk),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar("zero", dimless, 0.0),
                zeroGradientFvPatchScalarField::typeName
            )
        );

        if(!writeStochasticFields)
        {
            SPDFcMax[kk].writeOpt() = IOobject::NO_WRITE;
        }

    }

    #ifdef _dualFuelDualTable
    SPDFcMax[kk] = flamelets.cMax
    (
        runTime.deltaTValue(),SPDFZFuel1[kk],SPDFZFuel2[kk],SPDFZ[kk],SPDFZ2,SPDFc[kk],SPDFc2,ChiSt,Tu,p,ShSource
    );
    #else
    SPDFcMax[kk] = flamelets->cMax
    (
        runTime.deltaTValue(),SPDFZ[kk],SPDFZ2,SPDFc[kk],SPDFc2,ChiSt,Tu,p,ShSource
    );
    #endif

}


forAll(SPDFnormalizedC, kk)
{

    IOobject spdfcheader
    (
        "SPDFnormalizedCsf" + Foam::name(kk),
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ
    );

    // check if field exists and can be read
    if (spdfcheader.typeHeaderOk<volScalarField>(true))
    {

        SPDFnormalizedC.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "SPDFnormalizedCsf" + Foam::name(kk),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh
            )
        );

        if(!writeStochasticFields)
        {
            SPDFnormalizedC[kk].writeOpt() = IOobject::NO_WRITE;
        }

    }
    else
    {
        SPDFnormalizedC.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "SPDFnormalizedCsf" + Foam::name(kk),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                c
            )
        );

        if(!writeStochasticFields)
        {
            SPDFnormalizedC[kk].writeOpt() = IOobject::NO_WRITE;
        }

    }

}


//    c0.correctBoundaryConditions();
//    c.internalField() = c0.internalField();
//    c.correctBoundaryConditions();
//
//    cMax = flamelets->cMax
//    (
//        runTime.deltaTValue(),Z,Z2,c,c2,ChiSt,Tu,p,ShSource
//    );

