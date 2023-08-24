PtrList<volScalarField> SPDFT(nStochasticFields);
PtrList<volScalarField> SPDFTu(nStochasticFields);

PtrList<volScalarField> SPDFCp(nStochasticFields);
PtrList<volScalarField> SPDFCpu(nStochasticFields);

PtrList<volScalarField> SPDFh(nStochasticFields);
PtrList<volScalarField> SPDFhu(nStochasticFields);

PtrList<volScalarField> SPDFrho(nStochasticFields);
PtrList<volScalarField> SPDFrhou(nStochasticFields);

forAll(SPDFT, kk)
{

    IOobject spdfTheader
    (
        "spdfT" + Foam::name(kk),
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ
    );

    // check if field exists and can be read
    if (spdfTheader.typeHeaderOk<volScalarField>(true))
    {

        SPDFT.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "spdfTsf" + Foam::name(kk),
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
            SPDFT[kk].writeOpt() = IOobject::NO_WRITE;
        }

    }
    else
    {
        SPDFT.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "spdfTsf" + Foam::name(kk),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                T
            )
        );

        if(!writeStochasticFields)
        {
            SPDFT[kk].writeOpt() = IOobject::NO_WRITE;
        }

    }

}


forAll(SPDFTu, kk)
{

    IOobject spdfTuheader
    (
        "spdfTu" + Foam::name(kk),
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ
    );

    // check if field exists and can be read
    if (spdfTuheader.typeHeaderOk<volScalarField>(true))
    {

        SPDFTu.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "spdfTusf" + Foam::name(kk),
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
            SPDFTu[kk].writeOpt() = IOobject::NO_WRITE;
        }

    }
    else
    {
        SPDFTu.set
        (
            kk,
            new volScalarField
            (
                IOobject
                (
                    "spdfTusf" + Foam::name(kk),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                Tu
            )
        );

        if(!writeStochasticFields)
        {
            SPDFTu[kk].writeOpt() = IOobject::NO_WRITE;
        }

    }

}




forAll(SPDFCp, kk)
{
    SPDFCp.set
    (
        kk,
        new volScalarField
        (
            IOobject
            (
                "spdfCpsf" + Foam::name(kk),
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimEnergy/dimMass/T.dimensions()
        )
    );
}



forAll(SPDFCpu, kk)
{
    SPDFCpu.set
    (
        kk,
        new volScalarField
        (
            IOobject
            (
                "spdfCpusf" + Foam::name(kk),
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimEnergy/dimMass/T.dimensions()
        )
    );
}



forAll(SPDFrho, kk)
{
    SPDFrho.set
    (
        kk,
        new volScalarField
        (
            IOobject
            (
                "SPDFrho" + Foam::name(kk),
                mesh.time().timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::NO_WRITE
            ),
            rho
        )
    );
}

forAll(SPDFrhou, kk)
{
    SPDFrhou.set
    (
        kk,
        new volScalarField
        (
            IOobject
            (
                "SPDFrhou" + Foam::name(kk),
                mesh.time().timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::NO_WRITE
            ),
            rhou
        )
    );
}

#include "computeSPDFCp.H"

forAll(SPDFh, kk)
{

    wordList hBoundaryTypes(hs.boundaryField().size());

    const volScalarField::Boundary& tbf = SPDFT[kk].boundaryField();

    hBoundaryTypes = tbf.types();

    forAll(tbf, patchi)
    {
        if (isA<fixedValueFvPatchScalarField>(tbf[patchi]))
        {
            hBoundaryTypes[patchi] = fixedSPDFTotalEnthalpyFvPatchScalarField::typeName;
        }
        else if
        (
            isA<zeroGradientFvPatchScalarField>(tbf[patchi])
         || isA<fixedGradientFvPatchScalarField>(tbf[patchi])
        )
        {
            hBoundaryTypes[patchi] = gradientSPDFTotalEnthalpyFvPatchScalarField::typeName;
        }
        else if (isA<mixedFvPatchScalarField>(tbf[patchi]))
        {
            hBoundaryTypes[patchi] = mixedSPDFTotalEnthalpyFvPatchScalarField::typeName;
        }
    }

    SPDFh.set
    (
        kk,
        new volScalarField
        (
            IOobject
            (
                "spdfEnthalpysf" + Foam::name(kk),
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimEnergy/dimMass,
            hBoundaryTypes
        )
    );

    volScalarField& hsi = SPDFh[kk];
    const volScalarField& Ti = SPDFT[kk];

    const PtrList<volScalarField>& Yii = SPDFY[kk];

    forAll(hsi, celli)
    {
        gasHThermoPhysics mixture = 0.0 * Yii[0][celli] * gasProperties[0];
        forAll(Yii, ns)
        {
            mixture += Yii[ns][celli] * gasProperties[ns];
        }

        hsi[celli] = mixture.Ha(p[celli], Ti[celli]);
    }

    volScalarField::Boundary& hsib = hsi.boundaryFieldRef();

    forAll(hsi.boundaryField(), patchi)
    {
        forAll(hsi.boundaryField()[patchi], facei)
        {
            gasHThermoPhysics mixture = 0.0 * Yii[0].boundaryField()[patchi][facei] * gasProperties[0];
            forAll(Yii, ns)
            {
                mixture += Yii[ns].boundaryField()[patchi][facei] * gasProperties[ns];
            }

            hsib[patchi][facei] = mixture.Ha(p.boundaryField()[patchi][facei], Ti.boundaryField()[patchi][facei]);
        }
    }

    forAll(Ti.boundaryField(), patchi)
    {
        const fvPatchScalarField& pT = Ti.boundaryField()[patchi];
        fvPatchScalarField& ph = hsi.boundaryFieldRef()[patchi];
        const fvPatchScalarField& pp = p.boundaryField()[patchi];

        if (pT.fixesValue())
        {
            forAll(pT, facei)
            {

                gasHThermoPhysics mixture = 0.0 * gasProperties[0];

                forAll(Yii, ns)
                {
                    mixture += Yii[ns].boundaryField()[patchi][facei] * gasProperties[ns] ;
                }

                ph[facei] = mixture.Ha(pp[facei], pT[facei]);

            }
        }

    }

    hsi.correctBoundaryConditions();
    fields.add(hsi);

}


forAll(SPDFhu, kk)
{

    wordList hBoundaryTypes(hs.boundaryField().size());

    const volScalarField::Boundary& tbf = SPDFTu[kk].boundaryField();

    hBoundaryTypes = tbf.types();

    forAll(tbf, patchi)
    {
        if (isA<fixedValueFvPatchScalarField>(tbf[patchi]))
        {
            hBoundaryTypes[patchi] = fixedSPDFTotalUnburntEnthalpyFvPatchScalarField::typeName;
        }
        else if
        (
            isA<zeroGradientFvPatchScalarField>(tbf[patchi])
         || isA<fixedGradientFvPatchScalarField>(tbf[patchi])
        )
        {
            hBoundaryTypes[patchi] = gradientSPDFTotalUnburntEnthalpyFvPatchScalarField::typeName;
        }
        else if (isA<mixedFvPatchScalarField>(tbf[patchi]))
        {
            hBoundaryTypes[patchi] = mixedSPDFTotalUnburntEnthalpyFvPatchScalarField::typeName;
        }
    }

    SPDFhu.set
    (
        kk,
        new volScalarField
        (
            IOobject
            (
                "spdfUnburntEnthalpysf" + Foam::name(kk),
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimEnergy/dimMass,
            hBoundaryTypes
        )
    );

    volScalarField& hsi = SPDFhu[kk];
    const volScalarField& Ti = SPDFTu[kk];

    const PtrList<volScalarField>& Yii = SPDFYtracers[kk];

    forAll(hsi, celli)
    {
        gasHThermoPhysics mixture = 0.0 * Yii[0][celli] * gasProperties[0];
        forAll(Yii, ns)
        {
            mixture += Yii[ns][celli] * gasProperties[ns];
        }

        hsi[celli] = mixture.Ha(p[celli], Ti[celli]);
    }

    volScalarField::Boundary& hsib = hsi.boundaryFieldRef();

    forAll(hsi.boundaryField(), patchi)
    {
        forAll(hsi.boundaryField()[patchi], facei)
        {
            gasHThermoPhysics mixture = 0.0 * Yii[0].boundaryField()[patchi][facei] * gasProperties[0];
            forAll(Yii, ns)
            {
                mixture += Yii[ns].boundaryField()[patchi][facei] * gasProperties[ns];
            }

           hsib[patchi][facei] = mixture.Ha(p.boundaryField()[patchi][facei], Ti.boundaryField()[patchi][facei]);
        }
    }

    forAll(Ti.boundaryField(), patchi)
    {
        const fvPatchScalarField& pT = Ti.boundaryField()[patchi];
        fvPatchScalarField& ph = hsi.boundaryFieldRef()[patchi];
        const fvPatchScalarField& pp = p.boundaryField()[patchi];

        if (pT.fixesValue())
        {
            forAll(pT, facei)
            {

                gasHThermoPhysics mixture = 0.0 * gasProperties[0];

                forAll(Yii, ns)
                {
                    mixture += Yii[ns].boundaryField()[patchi][facei] * gasProperties[ns] ;
                }

                ph[facei] = mixture.Ha(pp[facei], pT[facei]);

            }
        }

    }

    hsi.correctBoundaryConditions();
    fields.add(hsi);

}
