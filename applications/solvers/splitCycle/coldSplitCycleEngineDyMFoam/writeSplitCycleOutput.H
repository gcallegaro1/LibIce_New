
    volScalarField oneField
    (
        IOobject
        (
            "one",
            runTime.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("one", dimless, 1.0),
        zeroGradientFvPatchScalarField::typeName
    );


    PExp << runTime.theta() << "\t" << chamberScVolumeAverage(p, mesh, "pistonCells") << endl;
    MassExp << runTime.theta() << "\t" << chamberScMassIntegral(rho, oneField, mesh, "pistonCells")*nSectors << endl;

    label pistonCCellsIndex = mesh.cellZones().findZoneID("pistonCCells");

    if(pistonCCellsIndex > -1)
    {
        PCompr << runTime.theta() << "\t" << chamberScVolumeAverage(p, mesh, "pistonCCells") << endl;
        MassCompr << runTime.theta() << "\t" << chamberScMassIntegral(rho, oneField, mesh, "pistonCCells")*nSectors << endl;
    }

