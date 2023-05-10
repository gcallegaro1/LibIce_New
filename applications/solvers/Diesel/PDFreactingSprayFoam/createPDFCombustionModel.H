
Info<< "Creating PDF combustion model\n" << endl;
autoPtr<PDFCombustionModel> scM
(
    PDFCombustionModel::New
    (
        combustionProperties,
        runTime,
        Y,
        thermo.he(),
        Z,
        rho,
        thermo,
        turbulence(),
        thermophysicalTransport(),
        fields,
        inertIndex
    )
);

