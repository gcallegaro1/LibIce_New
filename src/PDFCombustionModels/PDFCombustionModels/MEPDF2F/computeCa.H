    PtrList<PtrList<volScalarField>> ca(nMEPDFFields);

    forAll(ca, nf)
    {
        ca.set
        (
            nf,
            new PtrList<volScalarField>(Y().size())
        );

        forAll(ca[nf], ns)
        {
            ca[nf].set
            (
                ns,
                new volScalarField
                (
                    (
                        nut
                    )
                    *
                    (
                        fvc::grad(MEPDFFields()[nf].Y()[ns], "grad(MEPDF)") & fvc::grad(MEPDFFields()[nf].Y()[ns], "grad(MEPDF)")
                    )
                )
            );
        }
    }

    PtrList<volScalarField> caZ(nMEPDFFields);

    forAll(caZ, nf)
    {
        caZ.set
        (
            nf,
            new volScalarField
            (
                (
                    nut
                )
                *
                (
                    fvc::grad(MEPDFFields()[nf].Z(), "grad(MEPDF)") & fvc::grad(MEPDFFields()[nf].Z(), "grad(MEPDF)")
                )
            )
        );
    }

    PtrList<volScalarField> cah(nMEPDFFields);

    forAll(cah, nf)
    {
        cah.set
        (
            nf,
            new volScalarField
            (
                (
                    nut
                )
                *
                (
                    fvc::grad(MEPDFFields()[nf].h(), "grad(MEPDF)") & fvc::grad(MEPDFFields()[nf].h(), "grad(MEPDF)")
                )
            )
        );
    }